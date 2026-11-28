// Ports of LFRic's generic physics path in gungho_model (see physics.hpp).
#include "apps/gungho_model/physics.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/semi_implicit.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/idealised.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

constexpr int max_tri = 256;  // largest column (levels + 1) of operator_tri_solve

PhysicsFields& fields(Model& model) {
  if (!model.physics) throw std::runtime_error("gungho_model port: physics fields are not initialised");
  return *model.physics;
}

// enforce_lower_bound_kernel (cells to the last edge cell): field = max(field, bound).
void enforce_lower_bound(const Field& f, const r_def lower_bound) {
  const auto d = f.data();
  const kernels::Dofmap map = f.fs().dofmap();
  const int nlayers = f.fs().nlayers(), ndf = f.fs().ndf();
  psy::for_each_cell(
      "enforce_lower_bound", f.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          for (int df = 0; df < ndf; ++df) {
            const int i = map(cell, df) + k;
            if (d(i) < lower_bound) d(i) = lower_bound;
          }
      });
  f.set_dirty();
}

// sample_w3_to_wtheta_code (64-bit): linear interpolation in height, and
// in log space at the top when both values are positive.
void sample_w3_to_wtheta(Model& model, const Field& field_wt, const Field& field_w3) {
  const auto wt = field_wt.data();
  const kernels::ConstData w3 = field_w3.data(), hwt = model.height_wth.data(), hw3 = model.height_w3.data();
  const kernels::Dofmap map_wt = field_wt.fs().dofmap(), map_w3 = field_w3.fs().dofmap();
  const int nlayers = field_wt.fs().nlayers();
  psy::for_each_cell(
      "sample_w3_to_wtheta", field_wt.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int t = map_wt(cell, 0), m = map_w3(cell, 0);
        r_def denom = hw3(m + 1) - hw3(m);
        r_def upper = hwt(t) - hw3(m);
        r_def lower = hw3(m + 1) - hwt(t);
        wt(t) = upper / denom * w3(m + 1) + lower / denom * w3(m);
        for (int k = 1; k < nlayers; ++k) {
          denom = hw3(m + k) - hw3(m + k - 1);
          upper = hwt(t + k) - hw3(m + k - 1);
          lower = hw3(m + k) - hwt(t + k);
          wt(t + k) = upper / denom * w3(m + k) + lower / denom * w3(m + k - 1);
        }
        const int k = nlayers;
        denom = hw3(m + k - 1) - hw3(m + k - 2);
        upper = hwt(t + k) - hw3(m + k - 2);
        lower = hw3(m + k - 1) - hwt(t + k);
        r_def top;
        if (w3(m + k - 1) > 0.0 && w3(m + k - 2) > 0.0) {
          const r_def log_top = upper / denom * Kokkos::log(w3(m + k - 1)) + lower / denom * Kokkos::log(w3(m + k - 2));
          top = Kokkos::exp(log_top);
        } else {
          top = upper / denom * w3(m + k - 1) + lower / denom * w3(m + k - 2);
        }
        wt(t + k) = top;
      });
  field_wt.set_dirty();
}

// cart2sphere_scalar (coord_transform_mod), as in diagnostics.cpp.
KOKKOS_INLINE_FUNCTION void cart2sphere(const r_def vx, const r_def vy, const r_def vz, r_def& su, r_def& sv,
                                        r_def& sw) {
  const r_def t = vx * vx + vy * vy;
  const r_def r = Kokkos::sqrt(t + vz * vz);
  const r_def s1 = (-vy * su + vx * sv) / t;
  const r_def s2 = (-vx * vz * su - vy * vz * sv + t * sw) / (r * r * Kokkos::sqrt(t));
  sw = (vx * su + vy * sv + vz * sw) / r;
  const r_def phi = 0.5 * PI - Kokkos::acos(vz / r);
  su = s1 * r * Kokkos::cos(phi);
  sv = s2 * r;
}

// map_physics_winds with sample_physics_winds (native coordinates, lowest
// order, on the sphere): the zonal, meridional and radial wind at cell centres.
void map_physics_winds(Model& model, const Field& u1, const Field& u2, const Field& u3, const Field& wind) {
  const Coordinates& c = model.coordinates;
  if (c.transform.xyz || c.transform.to_stretch || !wind.fs().mesh().is_spherical())
    throw std::runtime_error("gungho_model port: map_physics_winds is ported for native coordinates on the sphere only");
  const std::array<Field, 3> wind_map = {Field(u1.fs_ptr(), "wind_map"), Field(u1.fs_ptr(), "wind_map"),
                                         Field(u1.fs_ptr(), "wind_map")};
  for (const Field& f : wind_map) builtins::setval_c(f, 0.0);
  dg_convert_hdiv_native(model, wind_map, wind);

  // nodal_xyz_coordinates at the W3 node (cells to the last edge cell).
  const FunctionSpace& w3 = u1.fs();
  const FunctionSpace& wx = c.chi[0].fs();
  const std::array<Field, 3> xyz = {Field(u1.fs_ptr(), "physical_chi"), Field(u1.fs_ptr(), "physical_chi"),
                                    Field(u1.fs_ptr(), "physical_chi")};
  for (const Field& f : c.chi) ops::exchange_if_dirty(f);
  ops::exchange_if_dirty(c.panel_id);
  {
    std::vector<std::array<r_def, 3>> centre = {w3.nodal_coords(0)};
    const kernels::Basis basis = wx.basis_at(centre, false);
    const kernels::ConstData chi1 = c.chi[0].data(), chi2 = c.chi[1].data(), chi3 = c.chi[2].data(),
                             pid = c.panel_id.data();
    const kernels::Dofmap map_chi = wx.dofmap(), map_w3 = w3.dofmap(), map_pid = c.panel_id.fs().dofmap();
    const auto x = xyz[0].data(), y = xyz[1].data(), z = xyz[2].data();
    const int nlayers = w3.nlayers(), ndf_chi = wx.ndf();
    const r_def radius = c.transform.scaled_radius;
    psy::for_each_cell(
        "nodal_xyz_coordinates", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int ipanel = static_cast<int>(pid(map_pid(cell, 0)));
          for (int k = 0; k < nlayers; ++k) {
            r_def p[3] = {0.0, 0.0, 0.0};
            for (int df = 0; df < ndf_chi; ++df) {
              const int i = map_chi(cell, df) + k;
              p[0] = p[0] + chi1(i) * basis(0, df, 0);
              p[1] = p[1] + chi2(i) * basis(0, df, 0);
              p[2] = p[2] + chi3(i) * basis(0, df, 0);
            }
            const int j = map_w3(cell, 0) + k;
            coords::alphabetar2xyz(p[0], p[1], p[2] + radius, ipanel, x(j), y(j), z(j));
          }
        });
  }
  // convert_cart2sphere_vector (dofs to the last annexed one).
  {
    const auto a = wind_map[0].data(), b = wind_map[1].data(), d = wind_map[2].data();
    const kernels::ConstData x = xyz[0].data(), y = xyz[1].data(), z = xyz[2].data();
    psy::for_each_dof(
        "convert_cart2sphere_vector", w3.last_dof_annexed(),
        KOKKOS_LAMBDA(const int df) { cart2sphere(x(df), y(df), z(df), a(df), b(df), d(df)); });
  }
  for (const Field& f : wind_map) f.set_dirty();
  builtins::setval_X(u1, wind_map[0]);
  builtins::setval_X(u2, wind_map[1]);
  builtins::setval_X(u3, wind_map[2]);
}

// Port of qsaturation (physics_common_mod): saturation mixing ratio at
// temperature T (K) and pressure p (mb).
KOKKOS_INLINE_FUNCTION r_def qsaturation(const r_def T, const r_def p) {
  const r_def tk0c = 273.15, qsa1 = 3.8, qsa2 = -17.2693882, qsa3 = 35.86, qsa4 = 6.109;
  if (T > qsa3 && p * Kokkos::exp(qsa2 * (T - tk0c) / (T - qsa3)) > qsa4)
    return qsa1 / (p * Kokkos::exp(qsa2 * (T - tk0c) / (T - qsa3)) - qsa4);
  return 999.0;
}

// Port of evap_condense_code (one dof).
KOKKOS_INLINE_FUNCTION void evap_condense_code(r_def& theta_inc, const r_def theta_n, r_def& mr_v_inc,
                                               r_def& mr_cl_inc, const r_def mr_v_n, const r_def mr_cl_n,
                                               const r_def exner_at_wt, const r_def Rd, const r_def Rv,
                                               const r_def cpd, const r_def cpv, const r_def cl,
                                               const r_def p_zero) {
  const r_def ref_temperature = 273.15;
  const r_def Lv0 = 2.501e6;  // latent_heat_h2o_condensation
  const r_def kappa = cpd / Rd;
  const r_def pressure = p_zero * idealised::fortran_real_pow(exner_at_wt, 1.0 / kappa);
  const r_def temperature = theta_n * exner_at_wt;
  const r_def cvd = cpd - Rd;
  const r_def cvv = cpv - Rv;
  const r_def cpm = cpd + mr_v_n * cpv + mr_cl_n * cl;
  const r_def cvm = cvd + mr_v_n * cvv + mr_cl_n * cl;
  const r_def Rm = Rd + mr_v_n * Rv;
  const r_def Lv = Lv0 - (cl - cpv) * (temperature - ref_temperature);
  const r_def mr_sat = qsaturation(temperature, 0.01 * pressure);
  r_def dm_v = (mr_v_n - mr_sat) / (1.0 + (mr_sat * idealised::fortran_real_pow(Lv, 2.0)) /
                                              (cpd * Rv * idealised::fortran_real_pow(temperature, 2.0)));
  if (dm_v < 0.0) dm_v = Kokkos::fmax(dm_v, -mr_cl_n);
  const r_def mr_cl_np1 = mr_cl_n + dm_v;
  const r_def theta_np1 =
      theta_n * (1.0 + dm_v * ((cvd * Lv / (cvm * cpd * temperature)) -
                               (Rv / cvm) * (1.0 - ((Rd * cpm) / (cpd * Rm)))));
  theta_inc = theta_np1 - theta_n;
  mr_v_inc = -dm_v;
  mr_cl_inc = mr_cl_np1 - mr_cl_n;
}

void require(const bool ok, const std::string& what) {
  if (!ok) throw std::runtime_error("gungho_model port: physics option not ported: " + what);
}

}  // namespace

void initialise_physics(Model& model) {
  const Settings& s = model.settings;
  const Settings::Physics& p = s.physics;
  require(p.unported.empty(), p.unported);
  require(p.cloud == "none" || p.cloud == "evap_condense", "cloud='" + p.cloud + "'");
  require(p.cloud != "evap_condense" || p.evap_condense_placement == "fast",
          "evap_condense_placement='" + p.evap_condense_placement + "'");
  require(p.cloud != "evap_condense" || s.moisture_formulation != "dry", "evap_condense with dry dynamics");
  require(p.sample_physics_scalars, "sample_physics_scalars=.false.");
  require(p.sample_physics_winds, "sample_physics_winds=.false.");
  require(s.use_wavedynamics, "use_wavedynamics=.false.");

  model.physics = std::make_shared<PhysicsFields>();
  PhysicsFields& f = *model.physics;
  f.exner_in_wth = Field(model.fs(FsKind::Wtheta), "exner_in_wth");
  f.theta_star = Field(model.fs(FsKind::Wtheta), "theta_star");
  f.u_star = Field(model.fs(FsKind::W2), "u_star");
  f.u_in_w3 = Field(model.fs(FsKind::W3), "u_in_w3");
  f.v_in_w3 = Field(model.fs(FsKind::W3), "v_in_w3");
  f.w_in_w3 = Field(model.fs(FsKind::W3), "w_in_w3");
  f.u_in_w2h = Field(model.fs(FsKind::W2H), "u_in_w2h");
  f.v_in_w2h = Field(model.fs(FsKind::W2H), "v_in_w2h");
  f.w_in_wth = Field(model.fs(FsKind::Wtheta), "w_in_wth");
  for (const Field* g : {&f.exner_in_wth, &f.theta_star, &f.u_star, &f.u_in_w3, &f.v_in_w3, &f.w_in_w3,
                         &f.u_in_w2h, &f.v_in_w2h, &f.w_in_wth})
    builtins::setval_c(*g, 0.0);

  if (p.zero_w2v_wind) {
    // set_any_dof_alg(u, T, 0): the top face of every cell (cells to the
    // first halo row).
    const auto u = model.u.data();
    const kernels::Dofmap map = model.u.fs().dofmap();
    const int nlayers = model.u.fs().nlayers();
    psy::for_each_cell(
        "set_any_dof", model.u.fs().mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k) u(map(cell, 5) + k) = 0.0;
        });
    model.u.set_dirty();
  }
  map_physics_fields(model);
}

void map_physics_fields(Model& model) {
  PhysicsFields& f = fields(model);
  // theta_in_w3, rho_in_wth and the wet densities are not used by any
  // ported scheme, so only exner_in_wth is mapped.
  sample_w3_to_wtheta(model, f.exner_in_wth, model.exner);
  map_physics_winds(model, f.u_in_w3, f.v_in_w3, f.w_in_w3, model.u);
  split_wind(model, f.u_in_w2h, f.v_in_w2h, f.w_in_wth, model.u);
  print_field_min_max(f.u_in_w3, "u_in_w3", LogLevel::Info);
  print_field_min_max(f.v_in_w3, "v_in_w3", LogLevel::Info);
  print_field_min_max(f.w_in_wth, "w_in_wth", LogLevel::Info);
}

void slow_physics(Model& model, const Field& du, const Field& dtheta, const std::array<Field, nummr>& mr) {
  builtins::setval_c(dtheta, 0.0);
  builtins::setval_c(du, 0.0);
  print_field_min_max(dtheta, "dtheta slow", LogLevel::Info);
  if (model.settings.moisture_formulation != "dry")
    for (const Field& m : mr) enforce_lower_bound(m, 0.0);
}

void calc_phys_predictors(Model& model, const Bundle& rhs_np1, const Bundle& rhs_adv, const Bundle& rhs_n,
                          const Bundle& state) {
  PhysicsFields& f = fields(model);
  FemConstants& c = *model.constants;
  // theta_star = M^-1 (rhs_adv + rhs_n), with the lowest-order Wtheta mass
  // matrix solved directly (operator_tri_solve_kernel).
  const Field dtheta(rhs_adv[igh_t].fs_ptr(), "dtheta");
  builtins::X_plus_Y(dtheta, rhs_adv[igh_t], rhs_n[igh_t]);
  {
    const auto y = f.theta_star.data();
    const kernels::ConstData x = dtheta.data();
    const Kokkos::View<const r_def***> m = c.mass_matrix(FsKind::Wtheta).matrix();
    const kernels::Dofmap map = f.theta_star.fs().dofmap();
    const int nlayers = f.theta_star.fs().nlayers();
    if (nlayers + 1 > max_tri) throw std::runtime_error("operator_tri_solve: too many layers");
    psy::for_each_cell(
        "operator_tri_solve", f.theta_star.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          r_def tri_p[max_tri], tri_0[max_tri], tri_m[max_tri],
              x_new[max_tri], tri_p_new[max_tri];
          tri_0[0] = 0.0;
          tri_m[0] = 0.0;
          for (int k = 0; k < nlayers; ++k) {
            const int ik = cell * nlayers + k;
            tri_0[k] = m(ik, 0, 0) + tri_0[k];
            tri_p[k] = m(ik, 0, 1);
            tri_m[k + 1] = m(ik, 1, 0);
            tri_0[k + 1] = m(ik, 1, 1);
          }
          tri_p[nlayers] = 0.0;
          const int ij = map(cell, 0);
          r_def denom = 1.0 / tri_0[0];
          tri_p_new[0] = tri_p[0] * denom;
          x_new[0] = x(ij) * denom;
          for (int k = 1; k <= nlayers; ++k) {
            denom = 1.0 / (tri_0[k] - tri_m[k] * tri_p_new[k - 1]);
            tri_p_new[k] = tri_p[k] * denom;
            x_new[k] = (x(ij + k) - tri_m[k] * x_new[k - 1]) * denom;
          }
          y(ij + nlayers) = x_new[nlayers];
          for (int k = nlayers - 1; k >= 0; --k) y(ij + k) = x_new[k] - tri_p_new[k] * y(ij + k + 1);
        });
    f.theta_star.set_dirty();
  }
  // u_star = u + M^-1 (rhs_n - rhs_np1 + rhs_adv).
  const Field du(rhs_adv[igh_u].fs_ptr(), "du"), rhsu_np1(rhs_adv[igh_u].fs_ptr(), "rhsu_np1");
  builtins::setval_c(du, 0.0);
  builtins::aX_plus_Y(rhsu_np1, -1.0, rhs_np1[igh_u], rhs_n[igh_u]);
  builtins::X_plus_Y(rhsu_np1, rhsu_np1, rhs_adv[igh_u]);
  mass_matrix_solver_alg(c, model.settings.solver, du, rhsu_np1);
  builtins::X_plus_Y(f.u_star, du, state[igh_u]);
}

void fast_physics(Model& model, const Field& du, const Field& dtheta) {
  const Settings& s = model.settings;
  PhysicsFields& f = fields(model);
  const Field theta_latest(f.theta_star.fs_ptr(), "theta_latest"), u_latest(f.u_star.fs_ptr(), "u_latest");
  builtins::setval_X(theta_latest, f.theta_star);
  builtins::setval_X(u_latest, f.u_star);
  if (s.physics.cloud == "evap_condense") {
    const Field dtheta_cld(dtheta.fs_ptr(), "dtheta_cld"), dmr_v(model.mr[imr_v].fs_ptr(), "dmr_v"),
        dmr_cl(model.mr[imr_cl].fs_ptr(), "dmr_cl");
    const r_def Rd = s.rd, cp = s.cp, p_zero = s.p_zero;
    const r_def Rv = s.theta_moist_source ? gas_constant_h2o : 0.0;
    const r_def cpv = s.theta_moist_source ? 1850.0 : 0.0;  // heat_capacity_h2o_vapour
    const r_def cl = s.theta_moist_source ? 4180.0 : 0.0;   // heat_capacity_h2o
    const auto ti = dtheta_cld.data(), mvi = dmr_v.data(), mci = dmr_cl.data();
    const kernels::ConstData tn = theta_latest.data(), mv = model.mr[imr_v].data(), mc = model.mr[imr_cl].data(),
                             ex = f.exner_in_wth.data();
    psy::for_each_dof(
        "evap_condense", dtheta_cld.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) {
          evap_condense_code(ti(df), tn(df), mvi(df), mci(df), mv(df), mc(df), ex(df), Rd, Rv, cp, cpv, cl, p_zero);
        });
    for (const Field* g : {&dtheta_cld, &dmr_v, &dmr_cl}) g->set_dirty();
    builtins::inc_X_plus_Y(theta_latest, dtheta_cld);
    builtins::inc_X_plus_Y(model.mr[imr_v], dmr_v);
    builtins::inc_X_plus_Y(model.mr[imr_cl], dmr_cl);
  }
  builtins::X_minus_Y(dtheta, theta_latest, f.theta_star);
  builtins::X_minus_Y(du, u_latest, f.u_star);
  print_field_min_max(dtheta, "dtheta fast", LogLevel::Info);
  if (s.moisture_formulation != "dry")
    for (const Field& m : model.mr) enforce_lower_bound(m, 0.0);
}

}  // namespace gungho_model
