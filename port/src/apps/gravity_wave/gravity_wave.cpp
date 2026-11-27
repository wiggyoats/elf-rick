#include "apps/gravity_wave/gravity_wave.hpp"

#include <cstdio>

#include <cmath>
#include <stdexcept>

#include "infrastructure/log.hpp"
#include "infrastructure/psy.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/columnwise.hpp"
#include "science/intergrid.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"

namespace gravity_wave {

using namespace lfric;

// ---------------------------------------------------------------------------
// Settings
// ---------------------------------------------------------------------------

Settings Settings::from_file(const std::string& path) {
  const NamelistFile nml(path);
  Settings s{};
  s.dt = nml.get_real("timestepping", "dt");
  s.alpha = nml.get_real("timestepping", "alpha");
  const r_def speed_of_sound = nml.get_real("gravity_wave_constants", "speed_of_sound");
  s.cs_square = speed_of_sound * speed_of_sound;
  s.b_space = nml.get_string("gravity_wave_constants", "b_space");
  s.bvf_square = nml.get_real("initial_temperature", "bvf_square");
  s.pert_width_scaling = nml.get_real("initial_temperature", "pert_width_scaling");
  // LFRic does not default a missing value: the variable keeps its "missing
  // data" marker, and the perturbation is centred on that many degrees.
  s.pert_centre =
      nml.raw("initial_temperature", "pert_centre") ? nml.get_real("initial_temperature", "pert_centre") : lfric::RMDI;
  s.surface_pressure = nml.get_real("initial_pressure", "surface_pressure");
  s.u0 = nml.get_real("initial_wind", "u0");
  if (nml.get_string("initial_wind", "profile", "none") != "none")
    throw std::runtime_error("gravity_wave port: only the initial wind profile 'none' is ported");
  s.gravity = nml.get_real("planet", "gravity");
  s.cp = nml.get_real("planet", "cp");
  s.rd = nml.get_real("planet", "rd");
  s.p_zero = nml.get_real("planet", "p_zero");
  s.scaling_factor = nml.get_real("planet", "scaling_factor");
  s.kappa = s.rd / s.cp;
  s.rotating = nml.get_logical("formulation", "rotating", false);
  s.l_multigrid = nml.get_logical("formulation", "l_multigrid", false);
  s.rehabilitate = nml.get_logical("finite_element", "rehabilitate", true);

  s.solver_method = nml.get_string("solver", "method");
  s.solver_preconditioner = nml.get_string("solver", "preconditioner");
  s.solver_maximum_iterations = nml.get_int("solver", "maximum_iterations");
  s.solver_tolerance = nml.get_real("solver", "tolerance");
  s.solver_monitor_convergence = nml.get_logical("solver", "monitor_convergence", true);
  s.solver_fail_on_non_converged = nml.get_logical("solver", "fail_on_non_converged", true);

  s.si_method = nml.get_string("mixed_solver", "si_method");
  s.si_preconditioner = nml.get_string("mixed_solver", "si_preconditioner");
  s.si_maximum_iterations = nml.get_int("mixed_solver", "si_maximum_iterations");
  s.mixed_gcrk = nml.get_int("mixed_solver", "gcrk");
  s.si_tolerance = nml.get_real("mixed_solver", "si_tolerance");
  s.si_monitor_convergence = nml.get_logical("mixed_solver", "monitor_convergence", true);
  s.si_fail_on_non_converged = nml.get_logical("mixed_solver", "fail_on_non_converged", true);

  s.helmholtz_method = nml.get_string("helmholtz_solver", "method");
  s.helmholtz_preconditioner = nml.get_string("helmholtz_solver", "preconditioner");
  s.si_pressure_maximum_iterations = nml.get_int("helmholtz_solver", "si_pressure_maximum_iterations");
  s.si_pressure_tolerance = nml.get_real("helmholtz_solver", "si_pressure_tolerance");
  s.si_pressure_monitor_convergence = nml.get_logical("helmholtz_solver", "monitor_convergence", true);
  s.si_pressure_fail_on_non_converged = nml.get_logical("helmholtz_solver", "fail_on_non_converged", true);

  if (s.l_multigrid) {
    s.chain_mesh_tags = nml.get_string_list("multigrid", "chain_mesh_tags");
    s.multigrid_chain_nitems = nml.get_int("multigrid", "multigrid_chain_nitems");
    s.n_presmooth = nml.get_int("multigrid", "n_presmooth");
    s.n_postsmooth = nml.get_int("multigrid", "n_postsmooth");
    s.n_coarsesmooth = nml.get_int("multigrid", "n_coarsesmooth");
    s.smooth_relaxation = nml.get_real("multigrid", "smooth_relaxation");
    if (static_cast<int>(s.chain_mesh_tags.size()) < s.multigrid_chain_nitems)
      throw std::runtime_error("gravity_wave: fewer chain_mesh_tags than multigrid_chain_nitems");
  }
  return s;
}

namespace {

// ---------------------------------------------------------------------------
// The Q operator: couples buoyancy to the vertical wind.
// ---------------------------------------------------------------------------

// Port of compute_q_operator_code: q(df2, dft) = integral of (b2_df2 . z) bt_dft,
// with z the vertical unit vector scaled by the layer depth. Each integrand
// is formed in 64 bits, converted to the operator's precision and summed there.
template <class Mat>
KOKKOS_INLINE_FUNCTION void compute_q_operator_code(const int cell, const int nlayers, const Mat& q, const int ndf_w2,
                                                    const kernels::Basis& basis_w2, const int ndf_wt,
                                                    const kernels::Basis& basis_wt, const int nqp_h, const int nqp_v,
                                                    const kernels::Weights& wqp_h, const kernels::Weights& wqp_v,
                                                    const Kokkos::View<const r_def*>& delta_z) {
  using Real = typename Mat::non_const_value_type;
  for (int k = 0; k < nlayers; ++k) {
    const r_def z_hat[3] = {0.0, 0.0, delta_z(k)};
    const int ik = k + cell * nlayers;
    for (int dft = 0; dft < ndf_wt; ++dft)
      for (int df2 = 0; df2 < ndf_w2; ++df2) {
        Real sum = 0;
        for (int qp2 = 0; qp2 < nqp_v; ++qp2)
          for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
            const int p = qp1 + qp2 * nqp_h;
            r_def dot = 0.0;
            for (int i = 0; i < 3; ++i) dot = dot + basis_w2(i, df2, p) * z_hat[i];
            const Real integrand = static_cast<Real>(wqp_h(qp1) * wqp_v(qp2) * dot * basis_wt(0, dft, p));
            sum = sum + integrand;
          }
        q(ik, df2, dft) = sum;
      }
  }
}

template <class Real>
OperatorT<Real> compute_q_operator(FemConstants& c, const FsKind b_space) {
  const auto w2 = c.fs(FsKind::W2);
  const auto wb = c.fs(b_space);
  OperatorT<Real> Q(w2, wb, "Q");
  const kernels::QuadratureViews qr(QuadratureXYoZ(2, 2, 2));
  const kernels::Basis basis_w2 = w2->basis_at(qr.points, false);
  const kernels::Basis basis_wt = wb->basis_at(qr.points, false);
  const int nlayers = w2->nlayers(), ndf_w2 = w2->ndf(), ndf_wt = wb->ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
  Kokkos::View<r_def*> dz("delta_z", nlayers);
  auto dz_host = Kokkos::create_mirror_view(dz);
  for (int k = 0; k < nlayers; ++k) dz_host(k) = w2->mesh().dz()[k];
  Kokkos::deep_copy(dz, dz_host);
  const Kokkos::View<const r_def*> delta_z = dz;
  const auto q = Q.matrix();
  const auto wh = qr.wqp_h, wv = qr.wqp_v;
  psy::for_each_cell(
      "compute_q_operator", w2->mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        compute_q_operator_code(cell, nlayers, q, ndf_w2, basis_w2, ndf_wt, basis_wt, nqp_h, nqp_v, wh, wv, delta_z);
      });
  return Q;
}

// 1 / (row sums of a mass matrix): the inverse of the "lumped" mass matrix.
template <class Real>
FieldT<Real> lumped_inverse(const OperatorT<Real>& mm) {
  const FieldT<Real> ones(mm.fs_to_ptr()), lumped(mm.fs_to_ptr());
  FieldT<Real> inverse(mm.fs_to_ptr());
  builtins::setval_c(ones, 1.0);
  builtins::setval_c(lumped, 0.0);
  ops::matrix_vector(lumped, ones, mm);
  builtins::X_divideby_Y(inverse, ones, lumped);
  trace("M_lumped_b", lumped);
  trace("Mb_lumped_inv", inverse);
  return inverse;
}

// ---------------------------------------------------------------------------
// Initial conditions
// ---------------------------------------------------------------------------

// Port of xyz2llr.
void xyz2llr(const r_def x, const r_def y, const r_def z, r_def& longitude, r_def& latitude, r_def& radius) {
  const r_def tol = 10.0e-8;
  if (x == 0.0) {
    longitude = y >= 0.0 ? 0.5 * PI : -0.5 * PI;
  } else {
    longitude = std::atan(y / x);
    if (x < 0.0) longitude = y >= 0.0 ? longitude + PI : longitude - PI;
  }
  radius = std::sqrt(x * x + y * y);
  if (std::fabs(radius) < tol) {
    latitude = z > 0.0 ? 0.5 * PI : -0.5 * PI;
    longitude = 0.0;
  } else {
    latitude = std::atan(z / radius);
  }
  radius = std::sqrt(x * x + y * y + z * z);
}

// Port of generate_global_gw_fields: background potential temperature of the
// DCMIP gravity-wave test at latitude lat and height z.
r_def background_theta(const Settings& s, const r_def lat, const r_def z) {
  const r_def T_EQUATOR = 300.0;
  const r_def p_equator = s.surface_pressure;
  const r_def bigG = s.gravity * s.gravity / (s.bvf_square * s.cp);
  r_def u00 = s.u0;
  if (s.rotating) throw std::runtime_error("gravity_wave port: rotating reference state is not ported");
  const r_def exp_fac = u00 * (std::cos(2.0 * lat) - 1.0);
  const r_def tsurf =
      bigG + (T_EQUATOR - bigG) * std::exp(-(s.u0 * s.bvf_square / (4.0 * (s.gravity * s.gravity))) * exp_fac);
  const r_def psurf =
      p_equator * std::exp((s.u0 / (4.0 * bigG * s.rd)) * exp_fac) * std::pow(tsurf / T_EQUATOR, s.cp / s.rd);
  const r_def pressure =
      psurf * std::pow((bigG / tsurf) * std::exp(-s.bvf_square * z / s.gravity) + 1.0 - (bigG / tsurf), s.cp / s.rd);
  const r_def temperature =
      bigG * (1.0 - std::exp(s.bvf_square * z / s.gravity)) + tsurf * std::exp(s.bvf_square * z / s.gravity);
  const r_def exner = std::pow(pressure / s.p_zero, s.kappa);
  return temperature / exner;
}

// Port of generate_global_gw_pert: the potential-temperature perturbation.
r_def perturbation_theta(const Settings& s, const r_def scaled_radius, const r_def lon, const r_def lat, const r_def z) {
  const r_def D = 625000.0, PHIC = 0.0, DELTA_THETA = 1.0, LZ = 10000.0;
  const r_def sin_tmp = std::sin(lat) * std::sin(PHIC);
  const r_def cos_tmp = std::cos(lat) * std::cos(PHIC);
  const r_def lambda_c = s.pert_centre / 180.0 * PI;
  const r_def r = scaled_radius * std::acos(sin_tmp + cos_tmp * std::cos(lon - lambda_c));
  const r_def D_scaled = s.pert_width_scaling * D / s.scaling_factor;
  const r_def shape_function = (D_scaled * D_scaled) / (D_scaled * D_scaled + r * r);
  return DELTA_THETA * shape_function * std::sin(PI * z / LZ);
}

// Port of analytic_buoyancy on the sphere.
r_def analytic_buoyancy(const Settings& s, const r_def scaled_radius, const r_def xyz[3]) {
  r_def lon, lat, radius;
  xyz2llr(xyz[0], xyz[1], xyz[2], lon, lat, radius);
  r_def lon2, lat2, r2;  // reference_profile converts again
  xyz2llr(xyz[0], xyz[1], xyz[2], lon2, lat2, r2);
  const r_def theta_0 = background_theta(s, lat2, r2 - scaled_radius);
  const r_def theta_p = perturbation_theta(s, scaled_radius, lon, lat, radius - scaled_radius);
  return theta_p / theta_0 * s.gravity;
}

// Port of initial_buoyancy_code over the whole mesh, on the host.
void initial_buoyancy(const Model& model, const Field& buoyancy) {
  const Coordinates& c = model.coordinates;
  for (const Field& chi : c.chi) ops::exchange_if_dirty(chi);
  ops::exchange_if_dirty(c.panel_id);
  const FunctionSpace& wt = buoyancy.fs();
  const FunctionSpace& wx = c.chi[0].fs();
  const coords::ChiTransform& t = c.transform;
  if (!t.xyz && t.to_stretch) throw std::runtime_error("gravity_wave port: stretched meshes are not ported");

  // The coordinate basis at the buoyancy space's nodal points.
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < wt.ndf(); ++df) nodes.push_back(wt.nodal_coords(df));
  const auto wx_basis = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), wx.basis_at(nodes, false));

  const auto chi1 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[0].data());
  const auto chi2 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[1].data());
  const auto chi3 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.chi[2].data());
  const auto panel = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c.panel_id.data());
  auto b = Kokkos::create_mirror_view(buoyancy.data());
  Kokkos::deep_copy(b, buoyancy.data());

  const int nlayers = wt.nlayers(), ndf_wt = wt.ndf(), ndf_wx = wx.ndf();
  std::vector<r_def> chi_1_e(ndf_wx), chi_2_e(ndf_wx), chi_3_e(ndf_wx);
  for (int cell = 0; cell < wt.mesh().last_halo_cell(1); ++cell) {
    const int ipanel = static_cast<int>(panel(c.panel_id.fs().dofmap_host(cell, 0)));
    for (int k = 0; k < nlayers; ++k) {
      for (int df0 = 0; df0 < ndf_wx; ++df0) {
        chi_1_e[df0] = chi1(wx.dofmap_host(cell, df0) + k);
        chi_2_e[df0] = chi2(wx.dofmap_host(cell, df0) + k);
        chi_3_e[df0] = chi3(wx.dofmap_host(cell, df0) + k);
      }
      for (int df = 0; df < ndf_wt; ++df) {
        r_def chi_wt[3] = {0.0, 0.0, 0.0};
        for (int df0 = 0; df0 < ndf_wx; ++df0) {
          chi_wt[0] = chi_wt[0] + chi_1_e[df0] * wx_basis(0, df0, df);
          chi_wt[1] = chi_wt[1] + chi_2_e[df0] * wx_basis(0, df0, df);
          chi_wt[2] = chi_wt[2] + chi_3_e[df0] * wx_basis(0, df0, df);
        }
        r_def xyz[3] = {chi_wt[0], chi_wt[1], chi_wt[2]};  // chi2xyz
        if (!t.xyz) coords::alphabetar2xyz(chi_wt[0], chi_wt[1], chi_wt[2] + t.scaled_radius, ipanel, xyz[0], xyz[1], xyz[2]);
        b(wt.dofmap_host(cell, df) + k) = analytic_buoyancy(model.settings, t.scaled_radius, xyz);
      }
    }
  }
  Kokkos::deep_copy(buoyancy.data(), b);
  buoyancy.set_dirty();
}

// ---------------------------------------------------------------------------
// Mass-matrix solve
// ---------------------------------------------------------------------------

// Port of mass_matrix_solver_alg for a W2 field: solves M y = x iteratively.
void mass_matrix_solver_w2(Model& model, const Field& y, const Field& x) {
  const Settings& s = model.settings;
  MassMatrixSolverSettings m;
  m.method = s.solver_method;
  m.preconditioner = s.solver_preconditioner;
  m.maximum_iterations = s.solver_maximum_iterations;
  m.tolerance = s.solver_tolerance;
  m.monitor_convergence = s.solver_monitor_convergence;
  m.fail_on_non_converged = s.solver_fail_on_non_converged;
  mass_matrix_solver_alg(*model.constants, m, y, x);
}

// ---------------------------------------------------------------------------
// The pressure (Helmholtz) operator and its preconditioners
// ---------------------------------------------------------------------------

using SolverLinearOperator = LinearOperatorT<r_solver>;
using SolverPreconditioner = PreconditionerT<r_solver>;
using SolverIterativeSolver = IterativeSolverT<r_solver>;

// Port of gw_pressure_operator_alg_mod: the operator obtained by eliminating
// wind and buoyancy from the mixed system, with lumped mass matrices.
class PressureOperator : public SolverLinearOperator {
 public:
  // level 0 is the prime mesh; higher levels are the coarser multigrid meshes.
  explicit PressureOperator(Model& model, const int level = 0)
      : model_(model), constants_(model.constants_at(level)) {
    log_event("Constructing pressure operator...");
    const Settings& s = model.settings;
    FemConstants& c = constants_;
    const auto wu = c.fs(FsKind::W2), wp = c.fs(FsKind::W3), wb = c.fs(FsKind::Wtheta);
    alpha_ = static_cast<r_solver>(s.alpha);
    grad_p_ = SolverField(wu);
    div_grad_p_ = SolverField(wp);
    const kernels::QuadratureViews qr(QuadratureXYoZ(2, 2, 2));

    const SolverOperator Mb(wb, wb, "Mb");
    ops::compute_mass_matrix_w_scalar(Mb, c.coordinates(), qr);
    const SolverField Mb_lumped_inv = lumped_inverse(Mb);

    const SolverOperator Q = compute_q_operator<r_solver>(c, FsKind::Wtheta);

    const SolverField ones_u(wu), M_lumped_u(wu), QT1(wb);
    Hb_lumped_inv_ = SolverField(wu);
    const Operator Mm(wu, wu, "Mm");
    const r_solver const1 = alpha_ * alpha_ * static_cast<r_solver>(s.dt * s.dt * s.bvf_square);
    ops::compute_mass_matrix_w2(Mm, c.coordinates(), qr);
    const SolverOperator Mu = Mm.copy_as<r_solver>("Mu");
    builtins::setval_c(ones_u, 1.0);
    builtins::setval_c(M_lumped_u, 0.0);
    builtins::setval_c(QT1, 0.0);
    ops::transpose_matrix_vector(QT1, ones_u, Q);
    builtins::inc_X_times_Y(QT1, Mb_lumped_inv);
    ops::matrix_vector(M_lumped_u, QT1, Q);
    builtins::inc_a_times_X(const1, M_lumped_u);
    ops::matrix_vector(M_lumped_u, ones_u, Mu);
    builtins::X_divideby_Y(Hb_lumped_inv_, ones_u, M_lumped_u);
    trace("QT1", QT1);
    trace("M_lumped_u", M_lumped_u);
    trace("Hb_lumped_inv", Hb_lumped_inv_);

    const Operator div_r_def(wp, wu, "div");
    ops::compute_div_operator(div_r_def, c.coordinates(), qr);
    div_ = div_r_def.copy_as<r_solver>("div_r_solver");
    log_event("done");
  }

  const SolverField& Hb_lumped_inv() const { return Hb_lumped_inv_; }

  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    const Settings& s = model_.settings;
    const SolverField& x_vec = x[0];
    const SolverField& y_vec = y[0];
    const SolverOperator& M3_inv = constants_.inverse_mass_matrix_w3_r_solver();
    const r_solver c = alpha_ * alpha_ * static_cast<r_solver>(s.dt * s.dt * s.cs_square);
    builtins::setval_c(grad_p_, 0.0);
    ops::transpose_matrix_vector(grad_p_, x_vec, div_);
    ops::enforce_bc(grad_p_);
    builtins::inc_X_times_Y(grad_p_, Hb_lumped_inv_);
    ops::dg_matrix_vector(div_grad_p_, grad_p_, div_);
    ops::dg_matrix_vector(y_vec, div_grad_p_, M3_inv);
    builtins::inc_aX_plus_Y(c, y_vec, x_vec);
    trace("op_x", x_vec);
    trace("op_grad_p", grad_p_);
    trace("op_div_grad_p", div_grad_p_);
    trace("op_y", y_vec);
  }

 private:
  Model& model_;
  FemConstants& constants_;
  r_solver alpha_;
  SolverField grad_p_, div_grad_p_, Hb_lumped_inv_;
  SolverOperator div_;
};

// Port of pressure_diag_precon_alg_mod: y = M3^-1 x.
class PressureDiagPreconditioner : public SolverPreconditioner {
 public:
  explicit PressureDiagPreconditioner(Model& model) : model_(model) {
    log_event("Constructing pressure preconditioner...");
    log_event("done");
  }
  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    ops::dg_matrix_vector(y[0], x[0], model_.constants->inverse_mass_matrix_w3_r_solver());
  }

 private:
  Model& model_;
};

// Port of gw_pressure_precon_alg_mod: the "tridiagonal" preconditioner. It
// approximates the pressure (Helmholtz) operator by one that couples each
// cell only to the cells above and below it, which can be inverted exactly
// column by column:
//   Hz = M3^-1 ( M3 + w_c ( Dh diag(M2h)^-1 Dh^T + Dv diag(M2v)^-1 Dv^T / (1 + w_N) ) )
// with w_c = (alpha dt)^2 cs^2 and w_N = (alpha dt)^2 N^2.
class PressureTridiagonalPreconditioner : public SolverPreconditioner {
 public:
  // level 0 is the prime mesh; higher levels are the coarser multigrid meshes.
  explicit PressureTridiagonalPreconditioner(Model& model, const int level = 0) {
    log_event("Constructing pressure preconditioner...");
    const Settings& s = model.settings;
    const r_solver omega2_c = static_cast<r_solver>(s.alpha * s.alpha * (s.dt * s.dt) * s.cs_square);
    const r_solver omega2_N = static_cast<r_solver>(s.alpha * s.alpha * (s.dt * s.dt) * s.bvf_square);
    build_Hz(model.constants_at(level), omega2_c, omega2_N);
    log_event("done");
  }

  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    builtins::setval_c(y[0], 0.0);
    ops::columnwise_op_appinv(y[0], x[0], Hz_, work_);
  }

 private:
  void build_Hz(FemConstants& c, const r_solver omega2_c, const r_solver omega2_N) {
    const Coordinates& coordinates = c.coordinates();
    const kernels::QuadratureViews& qr = c.quadrature();
    const auto w3 = c.fs(FsKind::W3), w2v = c.fs(FsKind::W2V), w2h = c.fs(FsKind::W2H);

    // Vertical and horizontal divergence, in solver precision.
    const Operator div_v_r_def(w3, w2v, "div_v");
    ops::compute_div_operator(div_v_r_def, coordinates, qr);
    const SolverOperator div_v = div_v_r_def.copy_as<r_solver>("div_v");
    const Operator div_h_r_def(w3, w2h, "div_h");
    ops::compute_div_operator(div_h_r_def, coordinates, qr);
    const SolverOperator div_h = div_h_r_def.copy_as<r_solver>("div_h");

    // The W3 mass matrix. The Fortran passes this kernel's "extended mesh"
    // flag as a variable it never sets. The reference build initialises
    // logicals to true, so the kernel takes every cell's cubed-sphere panel
    // from the first cell. That is reproduced here; see JOURNAL.md, Finding 7.
    const SolverOperator mm_w3(w3, w3, "mm_w3");
    const bool extend_mesh = true;
    ops::compute_mass_matrix_w_scalar(mm_w3, coordinates, qr, extend_mesh);
    const SolverOperator& mm_w3_inv = c.inverse_mass_matrix_w3_r_solver();

    // Vertical and horizontal velocity mass matrices.
    const Operator mm_v(w2v, w2v, "mm_w2v");
    ops::compute_mass_matrix_w2(mm_v, coordinates, qr);
    const SolverOperator mm_w2v = mm_v.copy_as<r_solver>("mm_w2v");
    ops::enforce_operator_bc(mm_w2v);
    const Operator mm_h(w2h, w2h, "mm_w2h");
    ops::compute_mass_matrix_w2(mm_h, coordinates, qr);
    const SolverOperator mm_w2h = mm_h.copy_as<r_solver>("mm_w2h");

    const SolverOperator grad_v(w2v, w3, "grad_v");
    ops::transpose_matrix(div_v, grad_v);

    // Assemble column by column.
    const ColumnwiseOperator mm_w3_cma(w3, w3), mm_w3_inv_cma(w3, w3), div_v_cma(w3, w2v), grad_v_cma(w2v, w3);
    const ColumnwiseOperator mm_w2v_inv_diag_cma(w2v, w2v, 1, 1, 0, 0), diag_DhMDhT_cma(w3, w3);
    ops::columnwise_op_asm(mm_w3, mm_w3_cma);
    ops::columnwise_op_asm(mm_w3_inv, mm_w3_inv_cma);
    ops::columnwise_op_asm(div_v, div_v_cma);
    ops::columnwise_op_asm(grad_v, grad_v_cma);
    ops::columnwise_op_asm_m2v_lumped_inv(mm_w2v, mm_w2v_inv_diag_cma);
    ops::columnwise_op_asm_diag_hmht(div_h, mm_w2h, diag_DhMDhT_cma);

    const ColumnwiseOperator tmp_1 = mm_w2v_inv_diag_cma.product(grad_v_cma);
    const ColumnwiseOperator tmp_2 = div_v_cma.product(tmp_1);
    const ColumnwiseOperator tmp_3 = diag_DhMDhT_cma.sum(tmp_2);
    const ColumnwiseOperator tmp_4 = mm_w3_cma.sum(tmp_3);
    Hz_ = mm_w3_inv_cma.product(tmp_4, "Hz");

    const r_solver alpha = omega2_c;
    const r_solver beta = omega2_c / (r_solver(1) + omega2_N);
    ops::columnwise_op_mul(mm_w2v_inv_diag_cma, grad_v_cma, tmp_1);
    ops::columnwise_op_mul(div_v_cma, tmp_1, tmp_2);
    ops::columnwise_op_scaledadd(diag_DhMDhT_cma, tmp_2, tmp_3, alpha, beta);
    ops::columnwise_op_scaledadd(mm_w3_cma, tmp_3, tmp_4, r_solver(1), r_solver(1));
    ops::columnwise_op_mul(mm_w3_inv_cma, tmp_4, Hz_);
  }

  ColumnwiseOperator Hz_;
  ops::ColumnwiseSolveWork work_;
};

// Port of multigrid_preconditioner_alg_mod: one V-cycle over the mesh
// hierarchy. On each level the error is smoothed by a few damped iterations
// u <- u - rho Hz^-1 (H u - b), where H is that level's pressure operator and
// Hz its vertical-only approximation; what the smoother leaves is restricted
// to the next coarser level, solved there the same way, and added back.
class MultigridPreconditioner : public SolverPreconditioner {
 public:
  // `fine_operator` is the pressure operator on the prime mesh.
  MultigridPreconditioner(Model& model, PressureOperator& fine_operator)
      : model_(model), n_level_(model.settings.multigrid_chain_nitems) {
    const Settings& s = model.settings;
    // The Fortran builds the finest level's vertical preconditioner first.
    Hz_.push_back(std::make_unique<PressureTridiagonalPreconditioner>(model, 0));
    rho_smooth_ = static_cast<r_solver>(s.smooth_relaxation);
    char rho[8];
    std::snprintf(rho, sizeof rho, "%3.1f", static_cast<double>(rho_smooth_));
    log_event("Multigrid_preconditioner_constructor[" + std::to_string(n_level_) + "]: setting smoothing parameters:" +
              rho + ":" + std::to_string(s.n_presmooth) + ":" + std::to_string(s.n_postsmooth) + ":" +
              std::to_string(s.n_coarsesmooth));
    log_event("construct_multigrid_preconditioner:make fields and operator on " + std::to_string(n_level_) + " levels");
    if (n_level_ > model.n_levels()) throw std::runtime_error("multigrid: more levels than meshes");

    H_.push_back(&fine_operator);
    for (int level = 0; level < n_level_; ++level) {
      const auto fs = model.constants_at(level).fs(FsKind::W3);
      auto vector = [&] { return SolverFieldVector({SolverField(fs)}); };
      u_.push_back(vector());
      b_.push_back(vector());
      r_.push_back(vector());
      res_.push_back(vector());
      if (level > 0) {
        coarse_H_.push_back(std::make_unique<PressureOperator>(model, level));
        H_.push_back(coarse_H_.back().get());
        Hz_.push_back(std::make_unique<PressureTridiagonalPreconditioner>(model, level));
      }
    }
  }

  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    builtins::setval_X(b_[0][0], x[0]);
    vcycle(0, true);
    builtins::setval_X(y[0], u_[0][0]);
  }

 private:
  void vcycle(const int level, const bool initial_solution_is_zero) {
    const Settings& s = model_.settings;
    if (level == n_level_ - 1) {
      smooth(s.n_coarsesmooth, level, true);
      return;
    }
    smooth(s.n_presmooth, level, initial_solution_is_zero);
    H_[level]->apply(u_[level], r_[level]);
    builtins::inc_aX_plus_Y(-1.0, r_[level][0], b_[level][0]);  // residual b - H u
    const MeshMap& map = model_.coarse_levels[level]->map_to_finer;
    ops::restrict_scalar_unweighted(b_[level + 1][0], r_[level][0], map);
    vcycle(level + 1, true);
    ops::prolong_scalar_unweighted(u_[level][0], u_[level + 1][0], map);
    smooth(s.n_postsmooth, level, false);
  }

  void smooth(const int nsmooth, const int level, const bool initial_solution_is_zero) {
    int first = 1;
    if (initial_solution_is_zero) {
      Hz_[level]->apply(b_[level], r_[level]);
      builtins::a_times_X(u_[level][0], rho_smooth_, r_[level][0]);
      first = 2;
    }
    const r_solver minus_rho = -rho_smooth_;
    for (int i = first; i <= nsmooth; ++i) {
      H_[level]->apply(u_[level], res_[level]);
      builtins::inc_X_minus_Y(res_[level][0], b_[level][0]);
      Hz_[level]->apply(res_[level], r_[level]);
      builtins::inc_X_plus_bY(u_[level][0], minus_rho, r_[level][0]);
    }
  }

  Model& model_;
  int n_level_;
  r_solver rho_smooth_;
  std::vector<PressureOperator*> H_;                                    // per level
  std::vector<std::unique_ptr<PressureOperator>> coarse_H_;             // owns levels 1...
  std::vector<std::unique_ptr<PressureTridiagonalPreconditioner>> Hz_;  // per level
  std::vector<SolverFieldVector> u_, b_, r_, res_;                      // per level
};

// Port of sci_null_preconditioner_alg_mod: y = x.
class NullPreconditioner : public SolverPreconditioner {
 public:
  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override { y.copy(x); }
};

// ---------------------------------------------------------------------------
// The mixed operator and its Schur-complement preconditioner
// ---------------------------------------------------------------------------

enum { igw_u = 0, igw_p = 1, igw_b = 2 };

// Port of gw_mixed_operator_alg_mod: the implicit operator acting on
// (wind, pressure, buoyancy).
class MixedOperator : public SolverLinearOperator {
 public:
  explicit MixedOperator(Model& model)
      : model_(model), Q_(compute_q_operator<r_solver>(*model.constants, FsKind::Wtheta)) {}

  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    const Settings& s = model_.settings;
    FemConstants& c = *model_.constants;
    // The Fortran converts these 64-bit operators to solver precision on
    // every application; the copies are kept here as they never change.
    if (!mm_wt_.is_initialised()) {
      mm_wt_ = c.mass_matrix(FsKind::Wtheta).copy_as<r_solver>("mm_wt");
      mm_w2_ = c.mass_matrix(FsKind::W2).copy_as<r_solver>("mm_w2");
      div_ = c.div().copy_as<r_solver>("div");
    }
    const SolverOperator& im3_div = c.im3_div_r_solver();
    const r_solver const1 = static_cast<r_solver>(-s.alpha * s.dt);
    const r_solver const2 = static_cast<r_solver>(s.alpha * s.dt * s.bvf_square);
    const r_solver const3 = static_cast<r_solver>(s.alpha * s.dt * s.cs_square);
    const SolverField &x_u = x[igw_u], &x_p = x[igw_p], &x_b = x[igw_b];
    const SolverField &y_u = y[igw_u], &y_p = y[igw_p], &y_b = y[igw_b];
    builtins::setval_c(y_u, 0.0);
    builtins::setval_c(y_b, 0.0);
    ops::transpose_matrix_vector(y_u, x_p, div_);
    ops::matrix_vector(y_u, x_b, Q_);
    ops::dg_matrix_vector(y_p, x_u, im3_div);
    ops::transpose_matrix_vector(y_b, x_u, Q_);
    builtins::inc_a_times_X(const1, y_u);
    builtins::inc_a_times_X(const2, y_b);
    ops::matrix_vector(y_u, x_u, mm_w2_);
    ops::enforce_bc(y_u);
    ops::matrix_vector(y_b, x_b, mm_wt_);
    builtins::inc_aX_plus_Y(const3, y_p, x_p);
    trace("mix_y_u", y_u);
    trace("mix_y_p", y_p);
    trace("mix_y_b", y_b);
  }

 private:
  Model& model_;
  SolverOperator Q_, mm_wt_, mm_w2_, div_;
};

// Port of gw_mixed_schur_precon_alg_mod: approximately solve the mixed system
// by reducing it to a pressure equation, solving that, and back-substituting.
class MixedSchurPreconditioner : public SolverPreconditioner {
 public:
  MixedSchurPreconditioner(Model& model, const SolverField& Hb_lumped_inv, SolverIterativeSolver& pressure_solver)
      : model_(model), pressure_solver_(pressure_solver) {
    log_event("Constructing gravity waves mixed preconditioner...");
    FemConstants& c = *model.constants;
    const auto wu = c.fs(FsKind::W2), wp = c.fs(FsKind::W3), wb = c.fs(FsKind::Wtheta);
    alpha_ = static_cast<r_solver>(model.settings.alpha);
    p_inc_ = SolverField(wp);
    b_inc_ = SolverField(wb);
    u_inc_ = SolverField(wu);
    rhs_u_ = SolverField(wu);
    rhs_p_ = SolverField(wp);
    mb_rb_ = SolverField(wb);
    hb_ru_ = SolverField(wu);
    const SolverOperator Mb = c.mass_matrix(FsKind::Wtheta).copy_as<r_solver>("Mb");
    Mb_lumped_inv_ = lumped_inverse(Mb);
    Q_ = compute_q_operator<r_solver>(c, FsKind::Wtheta);
    Hb_lumped_inv_ = SolverField(wu);
    builtins::setval_X(Hb_lumped_inv_, Hb_lumped_inv);
    div_ = c.div().copy_as<r_solver>("div");
    log_event("done");
  }

  void apply(const SolverFieldVector& x, const SolverFieldVector& y) override {
    builtins::setval_c(y[igw_u], 0.0);
    builtins::setval_c(y[igw_p], 0.0);
    builtins::setval_c(y[igw_b], 0.0);
    build_pressure_rhs(x);

    builtins::setval_c(p_inc_, 0.0);
    const SolverFieldVector pressure_x({SolverField(p_inc_.fs_ptr())}), pressure_b({SolverField(rhs_p_.fs_ptr())});
    builtins::setval_X(pressure_x[0], p_inc_);
    builtins::setval_X(pressure_b[0], rhs_p_);
    log_event("Schur preconditioner pressure solve:");
    pressure_solver_.apply(pressure_x, pressure_b);
    builtins::setval_X(p_inc_, pressure_x[0]);

    back_substitute(y, x);
  }

 private:
  void build_pressure_rhs(const SolverFieldVector& rhs0) {
    const Settings& s = model_.settings;
    const r_solver const1 = alpha_ * static_cast<r_solver>(s.dt);
    builtins::X_times_Y(mb_rb_, rhs0[igw_b], Mb_lumped_inv_);
    builtins::setval_c(rhs_u_, 0.0);
    ops::matrix_vector(rhs_u_, mb_rb_, Q_);
    builtins::inc_aX_plus_Y(const1, rhs_u_, rhs0[igw_u]);
    ops::enforce_bc(rhs_u_);

    const SolverOperator& div = model_.constants->im3_div_r_solver();
    const r_solver const2 = -alpha_ * static_cast<r_solver>(s.dt * s.cs_square);
    builtins::X_times_Y(hb_ru_, rhs_u_, Hb_lumped_inv_);
    ops::dg_matrix_vector(rhs_p_, hb_ru_, div);
    builtins::inc_aX_plus_Y(const2, rhs_p_, rhs0[igw_p]);
    log_field_minmax(LogLevel::Debug, "gw_pressure_rhs", rhs_p_);
    trace("sch_rhs_u", rhs_u_);
    trace("sch_rhs_p", rhs_p_);
  }

  void back_substitute(const SolverFieldVector& state, const SolverFieldVector& rhs) {
    const Settings& s = model_.settings;
    builtins::setval_c(u_inc_, 0.0);
    builtins::setval_c(b_inc_, 0.0);
    const r_solver const1 = alpha_ * static_cast<r_solver>(s.dt);
    ops::transpose_matrix_vector(u_inc_, p_inc_, div_);
    builtins::inc_aX_plus_Y(const1, u_inc_, rhs_u_);
    builtins::inc_X_times_Y(u_inc_, Hb_lumped_inv_);
    ops::enforce_bc(u_inc_);

    const r_solver const2 = -alpha_ * static_cast<r_solver>(s.dt * s.bvf_square);
    ops::transpose_matrix_vector(b_inc_, u_inc_, Q_);
    builtins::inc_aX_plus_Y(const2, b_inc_, rhs[igw_b]);
    builtins::inc_X_times_Y(b_inc_, Mb_lumped_inv_);

    trace("sch_u_inc", u_inc_);
    trace("sch_p_inc", p_inc_);
    trace("sch_b_inc", b_inc_);
    log_field_minmax(LogLevel::Debug, "u increment", u_inc_);
    log_field_minmax(LogLevel::Debug, "p increment", p_inc_);
    log_field_minmax(LogLevel::Debug, "b increment", b_inc_);

    builtins::inc_X_plus_Y(state[igw_u], u_inc_);
    builtins::inc_X_plus_Y(state[igw_p], p_inc_);
    builtins::inc_X_plus_Y(state[igw_b], b_inc_);
  }

  Model& model_;
  SolverIterativeSolver& pressure_solver_;
  r_solver alpha_;
  SolverField p_inc_, b_inc_, u_inc_, rhs_u_, rhs_p_, mb_rb_, hb_ru_, Mb_lumped_inv_, Hb_lumped_inv_;
  SolverOperator Q_, div_;
};

}  // namespace

// ---------------------------------------------------------------------------
// The time-stepping algorithm
// ---------------------------------------------------------------------------

struct Algorithm::Impl {
  Model& model;
  Operator Q;
  std::unique_ptr<PressureOperator> pressure_operator;
  std::unique_ptr<SolverPreconditioner> pressure_preconditioner;
  std::unique_ptr<SolverIterativeSolver> pressure_solver;
  std::unique_ptr<MixedOperator> mixed_operator;
  std::unique_ptr<SolverPreconditioner> mixed_preconditioner;
  std::unique_ptr<SolverIterativeSolver> mixed_solver;
  FieldVector state, state_n;
  SolverFieldVector rhs_n, state_inc;

  explicit Impl(Model& m) : model(m) {}
};

Algorithm::Algorithm(Model& model) : impl_(std::make_unique<Impl>(model)) {
  Impl& a = *impl_;
  const Settings& s = model.settings;
  FemConstants& c = *model.constants;
  const r_def pressure_solver_a_tol = 1.0e-12, mixed_solver_a_tol = 1.0e-12;

  auto make = [&] { return FieldVector({Field(c.fs(FsKind::W2)), Field(c.fs(FsKind::W3)), Field(c.fs(FsKind::Wtheta))}); };
  auto make_solver = [&] {
    return SolverFieldVector({SolverField(c.fs(FsKind::W2)), SolverField(c.fs(FsKind::W3)), SolverField(c.fs(FsKind::Wtheta))});
  };
  a.state = make();
  a.state_n = make();
  a.rhs_n = make_solver();
  a.state_inc = make_solver();
  a.Q = compute_q_operator<r_def>(c, FsKind::Wtheta);

  a.pressure_operator = std::make_unique<PressureOperator>(model);
  if (s.helmholtz_preconditioner == "multigrid") {
    if (!s.l_multigrid) throw std::runtime_error("gravity_wave: the multigrid preconditioner needs l_multigrid");
    a.pressure_preconditioner = std::make_unique<MultigridPreconditioner>(model, *a.pressure_operator);
  } else if (s.helmholtz_preconditioner == "tridiagonal")
    a.pressure_preconditioner = std::make_unique<PressureTridiagonalPreconditioner>(model);
  else if (s.helmholtz_preconditioner == "diagonal")
    a.pressure_preconditioner = std::make_unique<PressureDiagPreconditioner>(model);
  else if (s.helmholtz_preconditioner == "none")
    a.pressure_preconditioner = std::make_unique<NullPreconditioner>();
  else
    throw std::runtime_error("gravity_wave port: pressure preconditioner '" + s.helmholtz_preconditioner + "' is not ported");
  if (s.helmholtz_method == "bicgstab")
    a.pressure_solver = std::make_unique<BiCGStabT<r_solver>>(
        *a.pressure_operator, *a.pressure_preconditioner, s.si_pressure_tolerance, pressure_solver_a_tol,
        s.si_pressure_maximum_iterations, s.si_pressure_monitor_convergence, s.si_pressure_fail_on_non_converged);
  else if (s.helmholtz_method == "prec_only")
    a.pressure_solver = std::make_unique<PreconditionOnlyT<r_solver>>(*a.pressure_operator, *a.pressure_preconditioner,
                                                                      s.si_pressure_monitor_convergence);
  else
    throw std::runtime_error("gravity_wave port: pressure solver '" + s.helmholtz_method + "' is not ported");

  a.mixed_operator = std::make_unique<MixedOperator>(model);
  if (s.si_preconditioner != "pressure")
    throw std::runtime_error("gravity_wave port: mixed preconditioner '" + s.si_preconditioner + "' is not ported");
  a.mixed_preconditioner =
      std::make_unique<MixedSchurPreconditioner>(model, a.pressure_operator->Hb_lumped_inv(), *a.pressure_solver);
  if (s.si_method != "gcr") throw std::runtime_error("gravity_wave port: mixed solver '" + s.si_method + "' is not ported");
  a.mixed_solver = std::make_unique<GCRT<r_solver>>(*a.mixed_operator, *a.mixed_preconditioner, s.mixed_gcrk,
                                                    s.si_tolerance, mixed_solver_a_tol, s.si_maximum_iterations,
                                                    s.si_monitor_convergence, s.si_fail_on_non_converged);
  log_event("Gravity Wave: initialised timestepping algorithm");
}

Algorithm::~Algorithm() = default;

// Port of gravity_wave_alg_step.
void Algorithm::step() {
  Impl& a = *impl_;
  Model& model = a.model;
  const Settings& s = model.settings;
  FemConstants& c = *model.constants;
  const Operator& div = c.div();
  const Operator& m3_inv = c.inverse_mass_matrix_w3();

  builtins::setval_X(a.state[igw_u], model.wind);
  builtins::setval_X(a.state[igw_p], model.pressure);
  builtins::setval_X(a.state[igw_b], model.buoyancy);
  a.state_n.copy(a.state);

  const r_def const1 = -s.dt * s.cs_square;
  const r_def const2 = -s.dt * s.bvf_square;
  const Field rhs_p(c.fs(FsKind::W3));
  const FieldVector rdef_rhs_n = a.state.duplicate();

  // The explicit part of the step: the right-hand side of the mixed system,
  // in 64 bits.
  builtins::setval_c(rdef_rhs_n[igw_u], 0.0);
  builtins::setval_c(rdef_rhs_n[igw_b], 0.0);
  ops::transpose_matrix_vector(rdef_rhs_n[igw_u], a.state_n[igw_p], div);
  ops::matrix_vector(rdef_rhs_n[igw_u], a.state_n[igw_b], a.Q);
  ops::dg_matrix_vector(rhs_p, a.state_n[igw_u], div);
  ops::dg_matrix_vector(rdef_rhs_n[igw_p], rhs_p, m3_inv);
  ops::transpose_matrix_vector(rdef_rhs_n[igw_b], a.state_n[igw_u], a.Q);
  builtins::inc_a_times_X(s.dt, rdef_rhs_n[igw_u]);
  builtins::inc_a_times_X(const1, rdef_rhs_n[igw_p]);
  builtins::inc_a_times_X(const2, rdef_rhs_n[igw_b]);
  ops::enforce_bc(rdef_rhs_n[igw_u]);

  // The implicit solve for the increments, in solver precision.
  log_event("Gravity Wave: mixed solve:");
  for (int i = 0; i < 3; ++i) builtins::real_to_real_X(a.rhs_n[i], rdef_rhs_n[i]);
  a.state_inc.set_scalar(0.0);
  a.mixed_solver->apply(a.state_inc, a.rhs_n);

  const FieldVector rdef_state_inc = a.state.duplicate();
  for (int i = 0; i < 3; ++i) builtins::real_to_real_X(rdef_state_inc[i], a.state_inc[i]);
  a.state.axpy(1.0, rdef_state_inc);
  builtins::setval_X(model.wind, a.state[igw_u]);
  builtins::setval_X(model.pressure, a.state[igw_p]);
  builtins::setval_X(model.buoyancy, a.state[igw_b]);
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

void initialise(const std::string& program_name, Model& model) {
  if (model.settings.b_space != "wtheta") throw std::runtime_error("gravity_wave port: buoyancy must be in Wtheta");
  if (model.config.finite_element.element_order_h != 0 || model.config.finite_element.element_order_v != 0)
    throw std::runtime_error("gravity_wave port: lowest-order elements only");
  if (!model.settings.rehabilitate) throw std::runtime_error("gravity_wave port: rehabilitate must be true");

  const int stencil_depth = 2;
  model.meshes = init_mesh(model.config, stencil_depth);
  model.coordinates = init_fem(model.config, model.meshes, model.spaces);
  model.constants = std::make_unique<FemConstants>(model.meshes, model.coordinates, model.spaces);
  FemConstants& c = *model.constants;

  // The coarser meshes of the multigrid chain, each with its own coordinates
  // and operators, and the map from its cells to the next finer mesh's.
  if (model.settings.l_multigrid) {
    const Settings& s = model.settings;
    if (s.chain_mesh_tags.front() != model.config.base_mesh.prime_mesh_name)
      throw std::runtime_error("gravity_wave port: the multigrid chain must start at the prime mesh");
    const Mesh* finer = model.meshes.prime.get();
    for (std::size_t i = 1; i < s.chain_mesh_tags.size(); ++i) {
      auto level = std::make_unique<CoarseLevel>();
      level->meshes = init_mesh(model.config, stencil_depth, s.chain_mesh_tags[i]);
      level->coordinates = init_fem(model.config, level->meshes, model.spaces, false);
      level->constants = std::make_unique<FemConstants>(level->meshes, level->coordinates, model.spaces);
      level->map_to_finer = init_mesh_map(model.config, *level->meshes.prime, *finer);
      finer = level->meshes.prime.get();
      model.coarse_levels.push_back(std::move(level));
    }
  }

  log_event(program_name + ": Using Wtheta for buoyancy");
  model.wind = Field(c.fs(FsKind::W2), "wind");
  model.buoyancy = Field(c.fs(FsKind::Wtheta), "buoyancy");
  model.pressure = Field(c.fs(FsKind::W3), "pressure");

  // gw_init_fields_alg. The wind is the projection of an initial profile:
  // the solution of M wind = r_u. The only profile ported is "none", for
  // which the kernel that fills r_u leaves it at zero.
  log_event(program_name + ": Initialising prognostic fields");
  initial_buoyancy(model, model.buoyancy);
  const Field r_u(c.fs(FsKind::W2));
  builtins::setval_c(model.wind, 0.0);
  builtins::setval_c(r_u, 0.0);
  builtins::setval_c(model.pressure, 0.0);
  mass_matrix_solver_w2(model, model.wind, r_u);
  log_event(program_name + ": Initialised prognostic fields");

  model.algorithm = std::make_unique<Algorithm>(model);
}

void step(const std::string& /*program_name*/, Model& model, const int timestep) {
  log_event("Start of timestep " + std::to_string(timestep));
  model.algorithm->step();
  log_event("End of timestep " + std::to_string(timestep));
}

void finalise(const std::string& program_name, Model& model) {
  checksum_alg(program_name, {{model.wind, "wind"}, {model.buoyancy, "buoyancy"}, {model.pressure, "pressure"}});
  model.algorithm.reset();
  log_event(program_name + " completed.");
}

}  // namespace gravity_wave
