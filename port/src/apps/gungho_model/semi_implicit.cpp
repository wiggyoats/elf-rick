// The semi-implicit time step: ports of gungho's
// semi_implicit_timestep_alg_mod, rhs_alg_mod, semi_implicit_solver_alg_mod,
// mixed_operator_alg_mod, mixed_schur_preconditioner_alg_mod,
// pressure_operator_alg_mod and pressure_precon_alg_mod, with their kernels,
// for the dry, lowest-order configuration without physics.
//
// Each step iterates: transport with the latest wind (outer loop), then
// solve a linear system for corrections to wind and pressure about a
// reference state (inner loop). That system is solved by block GCR,
// preconditioned by reducing it to one equation for pressure.
#include <map>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "apps/gungho_model/tracer_transport.hpp"
#include "apps/gungho_model/semi_implicit.hpp"
#include "apps/gungho_model/atm_physics.hpp"
#include "apps/gungho_model/lam.hpp"
#include "apps/gungho_model/smagorinsky.hpp"
#include "apps/gungho_model/momentum.hpp"
#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/physics.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/parallel.hpp"
#include "infrastructure/psy.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/dynamics.hpp"
#include "science/mass_matrix_solver.hpp"
#include "science/operators.hpp"
#include "science/solver.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

using S = r_solver;
using SVector = FieldVectorT<S>;
using SConst = Kokkos::View<const S*>;
using SConstMatrix = Kokkos::View<const S***>;

// Dofs of a lowest-order W2 cell: the faces W, S, E, N, bottom, top.
enum { W2_W = 0, W2_S = 1, W2_E = 2, W2_N = 3, W2_B = 4, W2_T = 5 };
// Positions in the solver's vector of fields: horizontal wind, pressure,
// vertical wind.
enum { isol_u = 0, isol_uv = 0, isol_p = 1, isol_w = 2 };

inline constexpr int max_layers = 512;

void require_layers(const int nlayers) {
  if (nlayers + 1 > max_layers) throw std::runtime_error("semi-implicit solver: too many layers for the kernels");
}

// ---------------------------------------------------------------------------
// Splitting the wind into its horizontal (W2H) and vertical (W2V) parts
// ---------------------------------------------------------------------------

// Port of split_w2_field_kernel. (LFRic picks one cell to write each shared
// face from; writing it from both gives the same values.)
template <class Real>
void split_w2_field(const FieldT<Real>& uv, const FieldT<Real>& w, const FieldT<Real>& uvw) {
  const auto h = uv.data(), v = w.data();
  const Kokkos::View<const Real*> full = uvw.data();
  const kernels::Dofmap map_w2 = uvw.fs().dofmap(), map_w2h = uv.fs().dofmap(), map_w2v = w.fs().dofmap();
  const int nlayers = uvw.fs().nlayers();
  const Mesh& mesh = uvw.fs().mesh();
  psy::for_each_cell_coloured(
      "split_w2_field", mesh, mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int df = 0; df < 4; ++df)
          for (int k = 0; k < nlayers; ++k) h(map_w2h(cell, df) + k) = full(map_w2(cell, df) + k);
        for (int k = 0; k <= nlayers; ++k) v(map_w2v(cell, 0) + k) = full(map_w2(cell, W2_B) + k);
      });
  uv.set_dirty();
  w.set_dirty();
}

// Port of combine_w2_field_kernel.
template <class Real>
void combine_w2_field(const FieldT<Real>& uvw, const FieldT<Real>& uv, const FieldT<Real>& w) {
  const auto full = uvw.data();
  const Kokkos::View<const Real*> h = uv.data(), v = w.data();
  const kernels::Dofmap map_w2 = uvw.fs().dofmap(), map_w2h = uv.fs().dofmap(), map_w2v = w.fs().dofmap();
  const int nlayers = uvw.fs().nlayers();
  const Mesh& mesh = uvw.fs().mesh();
  psy::for_each_cell_coloured(
      "combine_w2_field", mesh, mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int df = 0; df < 4; ++df)
          for (int k = 0; k < nlayers; ++k) full(map_w2(cell, df) + k) = h(map_w2h(cell, df) + k);
        for (int k = 0; k <= nlayers; ++k) full(map_w2(cell, W2_B) + k) = v(map_w2v(cell, 0) + k);
      });
  uvw.set_dirty();
}

// ---------------------------------------------------------------------------
// The pressure (Helmholtz) operator and its preconditioner
// ---------------------------------------------------------------------------

// Port of scaled_matrix_vector_code: lhs += scalar M x y z, a column at a
// time (y and z live on lhs's space).
void scaled_matrix_vector(const SolverField& lhs_f, const SolverField& x, const SolverOperator& matrix,
                          const SolverField& y, const SolverField& z, const S scalar) {
  for (const SolverField* f : std::initializer_list<const SolverField*>{&x, &y, &z}) ops::exchange_if_dirty(*f);
  const FunctionSpace &w2 = lhs_f.fs(), &w3 = x.fs();
  const auto lhs = lhs_f.data();
  const SConst xd = x.data(), yd = y.data(), zd = z.data();
  const SConstMatrix m = matrix.matrix();
  const kernels::Dofmap map1 = w2.dofmap(), map2 = w3.dofmap();
  const int nlayers = w2.nlayers(), ndf1 = w2.ndf(), ndf2 = w3.ndf();
  psy::for_each_cell_coloured(
      "scaled_matrix_vector", w2.mesh(), w2.mesh().last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        for (int df = 0; df < ndf1; ++df) {
          const int i1 = map1(cell, df);
          for (int df2 = 0; df2 < ndf2; ++df2) {
            const int i2 = map2(cell, df2);
            for (int k = 0; k < nlayers; ++k)
              lhs(i1 + k) = lhs(i1 + k) + scalar * m(cell * nlayers + k, df, df2) * xd(i2 + k) * yd(i1 + k) * zd(i1 + k);
          }
        }
      });
  lhs_f.set_dirty();
}

// Port of apply_variable_hx_code (32-bit): the pressure equation's rows for a
// wind x and pressure p,
// lhs = M3 p + const_div div x + const_theta P3t (Mt^-1 Pt2 x),
// with the theta increment Pt2 x summed over the column first. Each MATMUL
// with a vector is a sequence of fused multiply-adds.
void apply_variable_hx(const SolverField& lhs_f, const SolverField& x, const SolverField& mt_inv_f,
                       const SolverField& pressure, const SolverOperator& div, const SolverOperator& p3t_op,
                       const SolverOperator& pt2_op, const SolverOperator& m3_op, const S const_div,
                       const S const_theta) {
  // No halo exchanges: the generated code makes none here (the pressure was
  // exchanged before scaled_matrix_vector, and an exchange of the wind would
  // replace this process's annexed values).
  const FunctionSpace &w3 = lhs_f.fs(), &w2 = x.fs(), &wt = mt_inv_f.fs();
  const auto lhs = lhs_f.data();
  const SConst xd = x.data(), mt_inv = mt_inv_f.data(), p = pressure.data();
  const SConstMatrix dv = div.matrix(), p3t = p3t_op.matrix(), pt2 = pt2_op.matrix(), m3 = m3_op.matrix();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_w2 = w2.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_w2 = w2.ndf(), ndf_wt = wt.ndf();
  constexpr int max_col = 2 * max_layers * kernels::max_ndf_local;
  if ((nlayers + 1) * ndf_wt > max_col) throw std::runtime_error("apply_variable_hx: column too long");
  psy::for_each_cell(
      "apply_variable_hx", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        // t is indexed from the column's smallest Wtheta dof.
        int is = map_wt(cell, 0);
        for (int df = 1; df < ndf_wt; ++df) is = map_wt(cell, df) < is ? map_wt(cell, df) : is;
        int ie = map_wt(cell, 0);
        for (int df = 1; df < ndf_wt; ++df) ie = map_wt(cell, df) > ie ? map_wt(cell, df) : ie;
        ie = ie + nlayers - 1;
        S t[max_col];
        for (int i = 0; i <= ie - is; ++i) t[i] = 0;
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          for (int df = 0; df < ndf_wt; ++df) {
            S te = 0;
            for (int j = 0; j < ndf_w2; ++j) te = coords::matmul_step(te, pt2(ik, df, j), xd(map_w2(cell, j) + k));
            t[map_wt(cell, df) + k - is] = t[map_wt(cell, df) + k - is] + te;
          }
        }
        for (int k = 0; k < nlayers; ++k) {
          const int ik = cell * nlayers + k;
          S t_e[kernels::max_ndf_local];
          for (int df = 0; df < ndf_wt; ++df) t_e[df] = t[map_wt(cell, df) + k - is] * mt_inv(map_wt(cell, df) + k);
          for (int df = 0; df < ndf_w3; ++df) {
            S a = 0, b = 0, c = 0;
            for (int j = 0; j < ndf_w3; ++j) a = coords::matmul_step(a, m3(ik, df, j), p(map_w3(cell, j) + k));
            for (int j = 0; j < ndf_w2; ++j) b = coords::matmul_step(b, dv(ik, df, j), xd(map_w2(cell, j) + k));
            for (int j = 0; j < ndf_wt; ++j) c = coords::matmul_step(c, p3t(ik, df, j), t_e[j]);
            lhs(map_w3(cell, df) + k) = a + const_div * b + const_theta * c;
          }
        }
      });
  lhs_f.set_dirty();
}

// Port of pressure_operator_type: y = H x (apply_helmholtz_operator_code).
class PressureOperator : public LinearOperatorT<S> {
 public:
  PressureOperator(Model& model, SiOperators& o) : model_(model), o_(o) {
    log_event("Constructing pressure operator...");
    log_event("done");
  }

  void apply(const SVector& x, const SVector& y) override {
    if (model_.k_h > 0 || model_.k_v > 0) {
      apply_higher_order(x[0], y[0]);
      return;
    }
    const SolverField &xf = x[0], &yf = y[0];
    ops::exchange_if_dirty(xf);
    const FunctionSpace& w3 = xf.fs();
    const auto yd = yf.data();
    const SConst xd = xf.data();
    const SConst c = o_.helmholtz[helm_c_i].data(), n = o_.helmholtz[helm_n_i].data(),
                 e = o_.helmholtz[helm_e_i].data(), s = o_.helmholtz[helm_s_i].data(),
                 w = o_.helmholtz[helm_w_i].data(), u = o_.helmholtz[helm_u_i].data(),
                 uu = o_.helmholtz[helm_uu_i].data(), d = o_.helmholtz[helm_d_i].data(),
                 dd = o_.helmholtz[helm_dd_i].data();
    const StencilDofmap& st = w3.stencil_cross(1);
    const Kokkos::View<const int***> smap = st.dofmap;  // (cell, self W S E N, df)
    const kernels::Dofmap map = w3.dofmap();
    const int nlayers = w3.nlayers();
    psy::for_each_cell(
        "apply_helmholtz_operator", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int m = map(cell, 0);
          for (int k = 0; k < nlayers; ++k)
            yd(m + k) = c(m + k) * xd(smap(cell, 0, 0) + k) + w(m + k) * xd(smap(cell, 1, 0) + k) +
                        s(m + k) * xd(smap(cell, 2, 0) + k) + e(m + k) * xd(smap(cell, 3, 0) + k) +
                        n(m + k) * xd(smap(cell, 4, 0) + k);
          for (int k = 0; k <= nlayers - 3; ++k) yd(m + k) = yd(m + k) + u(m + k) * xd(m + k + 1) + uu(m + k) * xd(m + k + 2);
          int k = nlayers - 2;
          yd(m + k) = yd(m + k) + u(m + k) * xd(m + k + 1);
          k = 1;
          yd(m + k) = yd(m + k) + d(m + k) * xd(m + k - 1);
          for (k = 2; k <= nlayers - 1; ++k) yd(m + k) = yd(m + k) + d(m + k) * xd(m + k - 1) + dd(m + k) * xd(m + k - 2);
        });
    yf.set_dirty();
    if (model_.lam) builtins::inc_X_times_Y(yf, model_.lam->mask_w3_rs.at(o_.level));
  }

 private:
  // Above lowest order there is no assembled stencil: y = H x applied as
  // grad_p = tau_u dt cp norm_u Hb div_star x (scaled_matrix_vector_code),
  // then the pressure equation's rows (apply_variable_hx_code).
  void apply_higher_order(const SolverField& xf, const SolverField& yf) {
    const SolverField& mt_lumped_inv = get_wtheta_normalisation_r_solver(model_, o_);
    const SolverField grad_p(o_.hb_lumped_inv.fs_ptr());
    builtins::setval_c(grad_p, 0.0);
    builtins::setval_c(yf, 0.0);
    for (const SolverField* f : std::initializer_list<const SolverField*>{&xf, &o_.hb_lumped_inv, &o_.u_normalisation}) ops::exchange_if_dirty(*f);
    scaled_matrix_vector(grad_p, xf, o_.div_star, o_.hb_lumped_inv, o_.u_normalisation, o_.tau_u_dt_cp);
    ops::enforce_bc(grad_p);
    apply_variable_hx(yf, grad_p, mt_lumped_inv, xf, o_.compound_div, o_.p3theta, o_.ptheta2v, o_.m3_exner_star,
                      o_.tau_r_dt, o_.tau_t_dt);
    if (model_.settings.si.normalise) builtins::inc_X_times_Y(yf, o_.helm_diag);
  }

  Model& model_;
  SiOperators& o_;
};

// Port of pressure_diag_preconditioner_type: y = M3^-1 x.
class PressureDiagPreconditioner : public PreconditionerT<S> {
 public:
  explicit PressureDiagPreconditioner(Model& model) : model_(model) {}
  void apply(const SVector& x, const SVector& y) override {
    ops::dg_matrix_vector(y[0], x[0], model_.constants->inverse_mass_matrix_w3_r_solver());
  }

 private:
  Model& model_;
};

// Port of pressure_preconditioner_type: solves the vertical (tridiagonal)
// part of the pressure operator column by column (tri_solve_code).
class PressurePreconditioner : public PreconditionerT<S> {
 public:
  explicit PressurePreconditioner(SiOperators& o) : o_(o) {
    log_event("Constructing pressure preconditioner...");
    log_event("done");
  }

  void apply(const SVector& x, const SVector& y) override {
    const SolverField &xf = x[0], &yf = y[0];
    const FunctionSpace& w3 = xf.fs();
    const auto yd = yf.data();
    const SConst xd = xf.data(), tri_0 = o_.tri_precon[tri_k].data(), tri_plus = o_.tri_precon[tri_kp1].data(),
                 tri_minus = o_.tri_precon[tri_km1].data();
    const kernels::Dofmap map = w3.dofmap();
    const int nlayers = w3.nlayers();
    require_layers(nlayers);
    psy::for_each_cell(
        "tri_solve", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int ij = map(cell, 0);
          S x_new[max_layers], tri_plus_new[max_layers];
          S denom = S(1) / tri_0(ij);
          tri_plus_new[0] = tri_plus(ij) * denom;
          x_new[0] = xd(ij) * denom;
          for (int k = 1; k <= nlayers - 1; ++k) {
            denom = S(1) / (tri_0(ij + k) - tri_minus(ij + k) * tri_plus_new[k - 1]);
            tri_plus_new[k] = tri_plus(ij + k) * denom;
            x_new[k] = (xd(ij + k) - tri_minus(ij + k) * x_new[k - 1]) * denom;
          }
          yd(ij + nlayers - 1) = x_new[nlayers - 1];
          for (int k = nlayers - 2; k >= 0; --k) yd(ij + k) = x_new[k] - tri_plus_new[k] * yd(ij + k + 1);
        });
    yf.set_dirty();
  }

 private:
  SiOperators& o_;
};

// Port of multigrid_preconditioner_alg_mod: one V-cycle over the multigrid
// levels, smoothing on each with a few damped iterations
// u <- u - rho Hz^-1 (H u - b) (H the level's pressure operator, Hz its
// tridiagonal part), as in the gravity_wave port.
class MultigridPreconditioner : public PreconditionerT<S> {
 public:
  MultigridPreconditioner(Model& model, std::vector<SiOperators>& levels, PressureOperator& fine_operator,
                          PressurePreconditioner& fine_preconditioner)
      : model_(model), n_level_(model.settings.multigrid_chain_nitems) {
    const Settings& s = model.settings;
    rho_smooth_ = static_cast<S>(s.smooth_relaxation);
    char rho[8];
    std::snprintf(rho, sizeof rho, "%3.1f", static_cast<double>(rho_smooth_));
    log_event("Multigrid_preconditioner_constructor[" + std::to_string(n_level_) + "]: setting smoothing parameters:" +
              rho + ":" + std::to_string(s.n_presmooth) + ":" + std::to_string(s.n_postsmooth) + ":" +
              std::to_string(s.n_coarsesmooth));
    log_event("construct_multigrid_preconditioner:make fields and operator on " + std::to_string(n_level_) + " levels");
    if (n_level_ > model.n_levels() || n_level_ > static_cast<int>(levels.size()))
      throw std::runtime_error("multigrid: more levels than meshes");
    H_.push_back(&fine_operator);
    Hz_.push_back(&fine_preconditioner);
    for (int level = 0; level < n_level_; ++level) {
      const auto fs = model.level(level).fs(FsKind::W3);
      const auto vector = [&] { return SVector({SolverField(fs)}); };
      u_.push_back(vector());
      b_.push_back(vector());
      r_.push_back(vector());
      res_.push_back(vector());
      if (level > 0) {
        owned_H_.push_back(std::make_unique<PressureOperator>(model, levels[level]));
        H_.push_back(owned_H_.back().get());
        owned_Hz_.push_back(std::make_unique<PressurePreconditioner>(levels[level]));
        Hz_.push_back(owned_Hz_.back().get());
      }
    }
  }

  void apply(const SVector& x, const SVector& y) override {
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
    builtins::inc_aX_plus_Y(S(-1), r_[level][0], b_[level][0]);  // residual b - H u
    const MeshMap& map = model_.coarse_levels[level]->map_to_finer;
    if (model_.lam) {
      const SolverField& mask = model_.lam->mask_w3_rs.at(level);
      ops::exchange_if_dirty(mask);
      ops::restrict_scalar_masked(b_[level + 1][0], r_[level][0], mask, map);
      vcycle(level + 1, true);
      ops::prolong_scalar_masked(u_[level][0], u_[level + 1][0], mask, map);
    } else {
      ops::restrict_scalar_unweighted(b_[level + 1][0], r_[level][0], map);
      vcycle(level + 1, true);
      ops::prolong_scalar_unweighted(u_[level][0], u_[level + 1][0], map);
    }
    smooth(s.n_postsmooth, level, false);
  }

  void smooth(const int nsmooth, const int level, const bool initial_solution_is_zero) {
    int first = 1;
    if (initial_solution_is_zero) {
      Hz_[level]->apply(b_[level], r_[level]);
      builtins::a_times_X(u_[level][0], rho_smooth_, r_[level][0]);
      first = 2;
    }
    const S minus_rho = -rho_smooth_;
    for (int i = first; i <= nsmooth; ++i) {
      H_[level]->apply(u_[level], res_[level]);
      builtins::inc_X_minus_Y(res_[level][0], b_[level][0]);
      Hz_[level]->apply(res_[level], r_[level]);
      builtins::inc_X_plus_bY(u_[level][0], minus_rho, r_[level][0]);
    }
  }

  Model& model_;
  int n_level_;
  S rho_smooth_;
  std::vector<PressureOperator*> H_;
  std::vector<PressurePreconditioner*> Hz_;
  std::vector<std::unique_ptr<PressureOperator>> owned_H_;
  std::vector<std::unique_ptr<PressurePreconditioner>> owned_Hz_;
  std::vector<SVector> u_, b_, r_, res_;
};

// ---------------------------------------------------------------------------
// The mixed (wind and pressure) operator
// ---------------------------------------------------------------------------

// Port of mixed_operator_type for split wind, discrete elimination and
// lowest order (apply_mixed_u_operator_code, assemble_w2h_from_w2hb_code and
// apply_mixed_wp_operator_code). Density and potential temperature have
// been eliminated; the vector is (horizontal wind, pressure, vertical wind).
class MixedOperator : public LinearOperatorT<S> {
 public:
  MixedOperator(Model& model, SiOperators& o) : model_(model), o_(o) {}

  void apply(const SVector& x, const SVector& y) override {
    // LFRic's "optimised operator" needs the vertical-only buoyancy terms.
    if (!model_.settings.p2theta_vert || model_.settings.si.eliminate_variables == "analytic") {
      if (model_.lam)
        throw std::runtime_error("gungho_model port: limited-area masks are ported for the optimised mixed operator only");
      apply_general(x, y);
      return;
    }
    const SolverField &x_uv = x[isol_uv], &x_p = x[isol_p], &x_w = x[isol_w];
    const SolverField &y_uv = y[isol_uv], &y_p = y[isol_p], &y_w = y[isol_w];
    // The kernels read only their own cells' dofs, so (as in the generated
    // Fortran) nothing is exchanged before them.
    const SolverField& mt_lumped_inv_f = get_wtheta_normalisation_r_solver(model_, o_);
    const SolverOperator& mm_vel_op = get_mm_w2_si_r_solver(model_, o_);

    const FunctionSpace &w2h = x_uv.fs(), &w2v = x_w.fs(), &w3 = x_p.fs();
    const FunctionSpace &w2 = o_.u_normalisation.fs(), &wt = mt_lumped_inv_f.fs();
    const Mesh& mesh = w2.mesh();
    const int nlayers = w2.nlayers();
    require_layers(nlayers);
    if (!y_uv_broken_.extent(0)) y_uv_broken_ = Kokkos::View<S***>("y_uv_broken", mesh.ncells_2d(), 4, nlayers);

    const auto broken = y_uv_broken_;
    const auto lhs_uv = y_uv.data(), lhs_w = y_w.data(), lhs_p = y_p.data();
    const SConst wind_uv = x_uv.data(), wind_w = x_w.data(), exner = x_p.data();
    const SConst norm_u = o_.u_normalisation.data(), mt_lumped_inv = mt_lumped_inv_f.data();
    const SConstMatrix mu_cd = mm_vel_op.matrix(), grad = o_.div_star.matrix(), pt2 = o_.ptheta2.matrix(),
                       p2t = o_.p2theta.matrix(), m3p = o_.m3_exner_star.matrix(), q32_rho = o_.compound_div.matrix(),
                       p3t = o_.p3theta.matrix();
    const kernels::Dofmap map_w2 = w2.dofmap(), map_w2h = w2h.dofmap(), map_w2v = w2v.dofmap(), map_w3 = w3.dofmap(),
                          map_wt = wt.dofmap();
    const S const_u = o_.tau_u_dt_cp, const_t = o_.tau_t_dt, const_r = o_.tau_r_dt;

    // Horizontal wind equation, cell by cell into a field with no shared dofs.
    psy::for_each_cell(
        "apply_mixed_u_operator", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int ij = cell * nlayers, iw3 = map_w3(cell, 0);
          for (int df = 0; df < 4; ++df) {
            const int iw2 = map_w2(cell, df);
            for (int k = 0; k < nlayers; ++k)
              broken(cell, df, k) = -const_u * norm_u(iw2 + k) * grad(ij + k, df, 0) * exner(iw3 + k);
          }
          for (int df2 = 0; df2 < 4; ++df2)
            for (int df = 0; df < 4; ++df) {
              const int iw2 = map_w2(cell, df);
              for (int k = 0; k < nlayers; ++k)
                broken(cell, df, k) =
                    broken(cell, df, k) + norm_u(iw2 + k) * mu_cd(ij + k, df, df2) * wind_uv(map_w2h(cell, df2) + k);
            }
          for (int df2 = 0; df2 < 2; ++df2)
            for (int df = 0; df < 4; ++df) {
              const int iw2 = map_w2(cell, df);
              for (int k = 0; k < nlayers; ++k)
                broken(cell, df, k) =
                    broken(cell, df, k) + norm_u(iw2 + k) * mu_cd(ij + k, df, 4 + df2) * wind_w(map_w2v(cell, df2) + k);
            }
        });
    // Add the two cells' values on each shared face. The broken field is
    // exchanged first so that faces on a partition edge get both cells.
    exchange_broken(w3);
    builtins::setval_c(y_uv, 0.0);
    psy::for_each_cell_coloured(
        "assemble_w2h_from_w2hb", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          for (int df = 0; df < 4; ++df)
            for (int k = 0; k < nlayers; ++k)
              lhs_uv(map_w2h(cell, df) + k) = lhs_uv(map_w2h(cell, df) + k) + broken(cell, df, k);
        });
    y_uv.set_dirty();

    // Vertical wind and pressure equations, a column at a time.
    psy::for_each_cell(
        "apply_mixed_wp_operator", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int ij = cell * nlayers, iw3 = map_w3(cell, 0), iwt = map_wt(cell, 0);
          const auto u_e = [&](const int k, const int df) {
            return df < 4 ? wind_uv(map_w2h(cell, df) + k) : wind_w(map_w2v(cell, df - 4) + k);
          };
          // The theta increment the wind implies, at each level of the column.
          S t_col[max_layers];
          for (int k = 0; k <= nlayers; ++k) t_col[k] = 0;
          for (int df = 0; df < 6; ++df) {
            for (int k = 0; k < nlayers; ++k) t_col[k] = t_col[k] - pt2(ij + k, 0, df) * u_e(k, df);
            for (int k = 0; k < nlayers; ++k) t_col[k + 1] = t_col[k + 1] - pt2(ij + k, 1, df) * u_e(k, df);
          }
          for (int k = 0; k <= nlayers; ++k) t_col[k] = t_col[k] * mt_lumped_inv(iwt + k) * const_t;

          const int base_v = map_w2v(cell, 0);
          for (int k = 0; k <= nlayers; ++k) lhs_w(base_v + k) = 0;
          for (int df = 0; df < 2; ++df) {
            const int iw2v = map_w2v(cell, df), iw2 = map_w2(cell, 4 + df);
            for (int k = 0; k < nlayers; ++k)
              lhs_w(iw2v + k) = lhs_w(iw2v + k) +
                                const_u * norm_u(iw2 + k) *
                                    (-p2t(ij + k, 4 + df, 0) * t_col[k] - p2t(ij + k, 4 + df, 1) * t_col[k + 1] -
                                     grad(ij + k, 4 + df, 0) * exner(iw3 + k));
          }
          for (int df2 = 0; df2 < 6; ++df2)
            for (int df = 0; df < 2; ++df) {
              const int iw2v = map_w2v(cell, df), iw2 = map_w2(cell, 4 + df);
              for (int k = 0; k < nlayers; ++k)
                lhs_w(iw2v + k) = lhs_w(iw2v + k) + norm_u(iw2 + k) * mu_cd(ij + k, 4 + df, df2) * u_e(k, df2);
            }
          lhs_w(map_w2v(cell, 0)) = 0;
          lhs_w(map_w2v(cell, 1) + nlayers - 1) = 0;

          for (int k = 0; k < nlayers; ++k)
            lhs_p(iw3 + k) = m3p(ij + k, 0, 0) * exner(iw3 + k) - p3t(ij + k, 0, 0) * t_col[k] -
                             p3t(ij + k, 0, 1) * t_col[k + 1];
          for (int df = 0; df < 6; ++df)
            for (int k = 0; k < nlayers; ++k)
              lhs_p(iw3 + k) = lhs_p(iw3 + k) + const_r * q32_rho(ij + k, 0, df) * u_e(k, df);
        });
    y_w.set_dirty();
    y_p.set_dirty();
    if (model_.lam) {
      // The LAM masks (split into horizontal and vertical parts).
      const SolverField& w2_mask = model_.lam->mask_w2_rs.at(o_.level);
      const SolverField w2h_mask(y_uv.fs_ptr(), "w2h_mask"), w2v_mask(y_w.fs_ptr(), "w2v_mask");
      split_w2_field(w2h_mask, w2v_mask, w2_mask);
      builtins::inc_X_times_Y(y_uv, w2h_mask);
      builtins::inc_X_times_Y(y_w, w2v_mask);
      builtins::inc_X_times_Y(y_p, model_.lam->mask_w3_rs.at(o_.level));
    }
  }

 private:
  // The mixed operator without the optimised set-up (invoke
  // apply_discretely_eliminated_mixed_lhs): the wind is combined into one W2
  // field, the theta increment it implies formed explicitly, and the wind
  // and pressure rows applied (apply_mixed_lu_operator_code,
  // apply_elim_mixed_lp_operator_code).
  void apply_general(const SVector& x, const SVector& y) {
    const bool split = model_.settings.si.split_w;
    const SolverField &x_uv = x[isol_uv], &x_p = x[isol_p];
    const SolverField &y_uv = y[isol_uv], &y_p = y[isol_p];
    const SolverField& mt_lumped_inv = get_wtheta_normalisation_r_solver(model_, o_);
    const SolverOperator& mm_vel_op = get_mm_w2_si_r_solver(model_, o_);
    const SolverField& norm = o_.u_normalisation;
    const FunctionSpace &w2 = norm.fs(), &w3 = x_p.fs(), &wt = mt_lumped_inv.fs();
    const Mesh& mesh = w2.mesh();
    const int nlayers = w2.nlayers();
    const S const_u = o_.tau_u_dt_cp, const_r = o_.tau_r_dt, minus_const_t = -o_.tau_t_dt;

    const bool analytic = model_.settings.si.eliminate_variables == "analytic";
    const SolverField x_uvw(norm.fs_ptr()), y_uvw(norm.fs_ptr()), x_t(mt_lumped_inv.fs_ptr());
    if (split)
      combine_w2_field(x_uvw, x_uv, x[isol_w]);
    else
      builtins::setval_X(x_uvw, x_uv);
    builtins::setval_c(x_t, 0.0);
    // Analytic elimination (invoke analytic_elim_mixed_lhs): theta takes no
    // part in the wind and pressure rows (x_t stays zero); its effect is in
    // q32_theta and q22, applied below.
    if (!analytic) {
    dg_inc_matrix_vector(x_t, x_uvw, o_.ptheta2);
    {
      const auto xd = x_t.data();
      const SConst yd = mt_lumped_inv.data();
      psy::for_each_dof(
          "inc_aX_times_Y", wt.last_dof_annexed(),
          KOKKOS_LAMBDA(const int df) { xd(df) = minus_const_t * xd(df) * yd(df); });
      x_t.set_dirty();
    }
    }
    builtins::setval_c(y_uvw, 0.0);
    ops::exchange_if_dirty(x_uvw);
    x_t.halo_exchange(1);
    ops::exchange_if_dirty(x_p);
    ops::exchange_if_dirty(norm);

    const auto lhs_u = y_uvw.data(), lhs_p = y_p.data();
    const SConst wind = x_uvw.data(), theta = x_t.data(), exner = x_p.data(), norm_u = norm.data();
    const SConstMatrix mu_cd = mm_vel_op.matrix(), grad = o_.div_star.matrix(), p2t = o_.p2theta.matrix(),
                       m3p = o_.m3_exner_star.matrix(), q32_rho = o_.compound_div.matrix(), p3t = o_.p3theta.matrix();
    const kernels::Dofmap map_w2 = w2.dofmap(), map_w3 = w3.dofmap(), map_wt = wt.dofmap();
    const int ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();
    require_layers(nlayers);
    psy::for_each_cell_coloured(
        "apply_mixed_lu_operator", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          for (int df1 = 0; df1 < ndf_w2; ++df1) {
            S lhs_t[max_layers];
            for (int k = 0; k < nlayers; ++k) lhs_t[k] = 0;
            for (int df2 = 0; df2 < ndf_w2; ++df2)
              for (int k = 0; k < nlayers; ++k)
                lhs_t[k] = lhs_t[k] + mu_cd(cell * nlayers + k, df1, df2) * wind(map_w2(cell, df2) + k);
            for (int df2 = 0; df2 < ndf_wt; ++df2)
              for (int k = 0; k < nlayers; ++k)
                lhs_t[k] = lhs_t[k] - const_u * p2t(cell * nlayers + k, df1, df2) * theta(map_wt(cell, df2) + k);
            for (int df2 = 0; df2 < ndf_w3; ++df2)
              for (int k = 0; k < nlayers; ++k)
                lhs_t[k] = lhs_t[k] - const_u * grad(cell * nlayers + k, df1, df2) * exner(map_w3(cell, df2) + k);
            for (int k = 0; k < nlayers; ++k) {
              const int i = map_w2(cell, df1) + k;
              lhs_u(i) = lhs_u(i) + norm_u(i) * lhs_t[k];
            }
          }
        });
    y_uvw.set_dirty();
    psy::for_each_cell(
        "apply_elim_mixed_lp_operator", mesh.last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          for (int k = 0; k < nlayers; ++k) {
            const int ik = cell * nlayers + k;
            for (int df = 0; df < ndf_w3; ++df) {
              // Three MATMULs of a row of an operator with a vector.
              S a = 0, b = 0, c = 0;
              for (int l = 0; l < ndf_w3; ++l) a = coords::matmul_step(a, m3p(ik, df, l), exner(map_w3(cell, l) + k));
              for (int l = 0; l < ndf_wt; ++l) b = coords::matmul_step(b, p3t(ik, df, l), theta(map_wt(cell, l) + k));
              for (int l = 0; l < ndf_w2; ++l)
                c = coords::matmul_step(c, q32_rho(ik, df, l), wind(map_w2(cell, l) + k));
              lhs_p(map_w3(cell, df) + k) = a - b + const_r * c;
            }
          }
        });
    y_p.set_dirty();
    if (analytic) {
      const SolverField q32t_p(y_p.fs_ptr()), q22u(norm.fs_ptr());
      builtins::setval_c(q32t_p, 0.0);
      ops::matrix_vector(q32t_p, x_uvw, o_.eliminated_q32_theta);
      builtins::inc_a_times_X(o_.tau_t_dt, q32t_p);
      builtins::inc_X_plus_Y(y_p, q32t_p);
      builtins::setval_c(q22u, 0.0);
      ops::matrix_vector(q22u, x_uvw, o_.eliminated_q22);
      builtins::inc_a_times_X(o_.tau_tu_dt2_cp, q22u);
      builtins::inc_X_minus_Y(y_uvw, q22u);
    }
    ops::enforce_bc(y_uvw);
    if (split)
      split_w2_field(y_uv, y[isol_w], y_uvw);
    else
      builtins::setval_X(y_uv, y_uvw);
  }

  // The halo exchange of LFRic's W2Hbroken field: each cell holds its own
  // four face values, so it is exchanged like four W3 fields.
  void exchange_broken(const FunctionSpace& w3) {
    const Mesh& mesh = w3.mesh();
    const int owned = mesh.last_edge_cell(), halo = mesh.last_halo_cell(1);
    if (halo == owned) return;
    const auto broken = y_uv_broken_;
    const kernels::Dofmap map = w3.dofmap();
    const int nlayers = w3.nlayers();
    const auto fs = model_.fs(FsKind::W3);
    for (int f = 0; f < 4; ++f) {
      const SolverField face(fs, "y_uv_broken_face");
      const auto d = face.data();
      psy::for_each_cell(
          "pack_broken", owned, KOKKOS_LAMBDA(const int cell) {
            for (int k = 0; k < nlayers; ++k) d(map(cell, 0) + k) = broken(cell, f, k);
          });
      face.set_dirty();
      face.halo_exchange(1);
      Kokkos::parallel_for(
          "unpack_broken", Kokkos::RangePolicy<>(owned, halo), KOKKOS_LAMBDA(const int cell) {
            for (int k = 0; k < nlayers; ++k) broken(cell, f, k) = d(map(cell, 0) + k);
          });
    }
  }

  Model& model_;
  SiOperators& o_;
  Kokkos::View<S***> y_uv_broken_;  // (cell, horizontal face, layer)
};

// Port of mixed_schur_preconditioner_type: approximately inverts the mixed
// operator by eliminating the wind with a lumped (diagonal) mass matrix,
// solving the resulting pressure equation, and substituting back.
class MixedSchurPreconditioner : public PreconditionerT<S> {
 public:
  MixedSchurPreconditioner(Model& model, SiOperators& o, IterativeSolverT<S>& pressure_solver)
      : model_(model),
        o_(o),
        pressure_solver_(pressure_solver),
        rhs_u_(model.fs(FsKind::W2)),
        pressure_b_({SolverField(model.fs(FsKind::W3))}),
        pressure_x_({SolverField(model.fs(FsKind::W3))}) {
    log_event("Constructing approximate Schur mixed preconditioner...", LogLevel::Debug);
    log_event("done", LogLevel::Debug);
  }

  void apply(const SVector& x, const SVector& y) override {
    build_pressure_rhs(x);
    pressure_x_.set_scalar(0.0);
    log_event("Schur preconditioner pressure solve:", LogLevel::Debug);
    pressure_solver_.apply(pressure_x_, pressure_b_);
    back_substitute(y);
  }

 private:
  // Port of build_pressure_rhs (opt_apply_variable_hx_code).
  void build_pressure_rhs(const SVector& rhs0) {
    const SolverField& rhs = pressure_b_[0];
    const SolverField& rhs_p = rhs0[isol_p];
    const SolverField rhs_uvw(rhs_u_.fs_ptr());
    if (model_.settings.si.split_w)
      combine_w2_field(rhs_uvw, rhs0[isol_uv], rhs0[isol_w]);
    else
      builtins::setval_X(rhs_uvw, rhs0[isol_u]);
    builtins::X_times_Y(rhs_u_, rhs_uvw, o_.hb_lumped_inv);
    if (model_.lam) builtins::inc_X_times_Y(rhs_u_, model_.lam->mask_w2_rs.at(o_.level));
    if (model_.settings.si.eliminate_variables == "analytic") {
      apply_analytic_q32_rhs(rhs, rhs_p);
      if (model_.lam) builtins::inc_X_times_Y(rhs, model_.lam->mask_w3_rs.at(o_.level));
      if (model_.settings.si.normalise) builtins::inc_X_times_Y(rhs, o_.helm_diag);
      return;
    }
    const SolverField& mt_lumped_inv = get_wtheta_normalisation_r_solver(model_, o_);
    const SolverField rhs_d(rhs.fs_ptr());
    builtins::setval_c(rhs_d, 0.0);
    // No halo exchange here: the kernel reads only the cells' own dofs, and
    // the Fortran uses the values computed on this process (see JOURNAL.md).

    const FunctionSpace &w3 = rhs.fs(), &w2 = rhs_u_.fs(), &wt = mt_lumped_inv.fs();
    const auto lhs = rhs.data();
    const SConst xd = rhs_u_.data(), mt_inv = mt_lumped_inv.data(), pressure = rhs_d.data(), rp = rhs_p.data();
    const SConstMatrix div = o_.compound_div.matrix(), p3t = o_.p3theta.matrix(), pt2 = o_.ptheta2v.matrix(),
                       m3 = o_.m3_rho_star.matrix();
    const kernels::Dofmap map_w3 = w3.dofmap(), map_w2 = w2.dofmap(), map_wt = wt.dofmap();
    const int nlayers = w3.nlayers();
    const S const_div = -o_.tau_r_dt, const_theta = -o_.tau_t_dt;
    psy::for_each_cell(
        "opt_apply_variable_hx", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          const int w25 = map_w2(cell, W2_B), w26 = map_w2(cell, W2_T), w31 = map_w3(cell, 0);
          const int wt1 = map_wt(cell, 0), wt2 = map_wt(cell, 1);
          for (int k = 0; k < nlayers; ++k) {
            const int ik = cell * nlayers + k;
            // The theta increment at the bottom and top of the cell: each
            // level takes the vertical wind of the cells below and above it.
            S t_e1, t_e2;
            if (k == 0)
              t_e1 = mt_inv(wt1 + k) * p3t(ik, 0, 0) * (pt2(ik, 0, 4) * xd(w25 + k) + pt2(ik, 0, 5) * xd(w26 + k));
            else
              t_e1 = mt_inv(wt1 + k) * p3t(ik, 0, 0) *
                     (pt2(ik, 0, 4) * xd(w25 + k) + pt2(ik - 1, 1, 4) * xd(w25 + k - 1) + pt2(ik, 0, 5) * xd(w26 + k) +
                      pt2(ik - 1, 1, 5) * xd(w26 + k - 1));
            if (k == nlayers - 1)
              t_e2 = mt_inv(wt2 + k) * p3t(ik, 0, 1) * (pt2(ik, 1, 4) * xd(w25 + k) + pt2(ik, 1, 5) * xd(w26 + k));
            else
              t_e2 = mt_inv(wt2 + k) * p3t(ik, 0, 1) *
                     (pt2(ik, 1, 4) * xd(w25 + k) + pt2(ik + 1, 0, 4) * xd(w25 + k + 1) + pt2(ik, 1, 5) * xd(w26 + k) +
                      pt2(ik + 1, 0, 5) * xd(w26 + k + 1));
            const S div_u = div(ik, 0, 0) * xd(map_w2(cell, 0) + k) + div(ik, 0, 1) * xd(map_w2(cell, 1) + k) +
                            div(ik, 0, 2) * xd(map_w2(cell, 2) + k) + div(ik, 0, 3) * xd(map_w2(cell, 3) + k) +
                            div(ik, 0, 4) * xd(w25 + k) + div(ik, 0, 5) * xd(w26 + k);
            lhs(w31 + k) = m3(ik, 0, 0) * pressure(w31 + k) + const_div * div_u + const_theta * (t_e1 + t_e2) + rp(w31 + k);
          }
        });
    rhs.set_dirty();
    if (model_.lam) builtins::inc_X_times_Y(rhs, model_.lam->mask_w3_rs.at(o_.level));
    if (model_.settings.si.normalise) builtins::inc_X_times_Y(rhs, o_.helm_diag);
    trace_solver_field("schur_rhs_u", rhs_u_);
    trace_solver_field("schur_rhs_p", rhs);
    // Debugging aid: LFRIC_DUMP_SCHUR writes the first call's fields per
    // process as raw binary, to compare with the instrumented Fortran.
    static int calls = 0;
    if (++calls == 1 && std::getenv("LFRIC_DUMP_SCHUR")) {
      const auto dump = [](const std::string& label, const SolverField& f) {
        const std::string name = "pdump_" + label + "_r" + std::to_string(parallel::rank()) + ".bin";
        const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
        std::FILE* out = std::fopen(name.c_str(), "wb");
        std::fwrite(h.data(), sizeof(S), h.extent(0), out);
        std::fclose(out);
      };
      dump("hb", o_.hb_lumped_inv);
      dump("un", o_.u_normalisation);
      dump("uvw", rhs_uvw);
      dump("rhs_u", rhs_u_);
      dump("rhs_p", rhs);
      dump("in_p", rhs_p);
      dump("in_uv", rhs0[isol_uv]);
      dump("in_w", rhs0[isol_w]);
    }
  }

  // Port of apply_analytic_q32_rhs_code then X_minus_Y: the pressure rhs
  // rhs_p - (tau_r q32_rho + tau_t q32_theta) rhs_u, over owned cells.
  void apply_analytic_q32_rhs(const SolverField& rhs, const SolverField& rhs_p) {
    const SolverField r_p(rhs.fs_ptr());
    const FunctionSpace &w3 = rhs.fs(), &w2 = rhs_u_.fs();
    const auto lhs = r_p.data();
    const SConst ru = rhs_u_.data();
    const SConstMatrix q_rho = o_.compound_div.matrix(), q_theta = o_.eliminated_q32_theta.matrix();
    const kernels::Dofmap map_w3 = w3.dofmap(), map_w2 = w2.dofmap();
    const int nlayers = w3.nlayers(), ndf_w2 = w2.ndf(), ndf_w3 = w3.ndf();
    const S const_r = o_.tau_r_dt, const_t = o_.tau_t_dt;
    psy::for_each_cell(
        "apply_analytic_q32_rhs", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
          for (int df1 = 0; df1 < ndf_w3; ++df1)
            for (int k = 0; k < nlayers; ++k) lhs(map_w3(cell, df1) + k) = 0;
          for (int df2 = 0; df2 < ndf_w2; ++df2)
            for (int df1 = 0; df1 < ndf_w3; ++df1) {
              const int i1 = map_w3(cell, df1), i2 = map_w2(cell, df2);
              for (int k = 0; k < nlayers; ++k) {
                const int ik = cell * nlayers + k;
                lhs(i1 + k) = lhs(i1 + k) + const_r * q_rho(ik, df1, df2) * ru(i2 + k) +
                              const_t * q_theta(ik, df1, df2) * ru(i2 + k);
              }
            }
        });
    r_p.set_dirty();
    builtins::X_minus_Y(rhs, rhs_p, r_p);
  }

  // Port of back_substitute (schur_backsub_code): the wind that goes with
  // the pressure just solved for.
  void back_substitute(const SVector& state) {
    const SolverField& exner_inc = pressure_x_[0];
    if (!model_.settings.si.split_w) {
      // compute_increments: u = tau_u dt cp norm_u Hb div_star p + rhs_u
      const SolverField u_inc(rhs_u_.fs_ptr());
      builtins::setval_c(u_inc, 0.0);
      scaled_matrix_vector(u_inc, exner_inc, o_.div_star, o_.u_normalisation, o_.hb_lumped_inv, o_.tau_u_dt_cp);
      builtins::inc_X_plus_Y(u_inc, rhs_u_);
      ops::enforce_bc(u_inc);
      if (model_.lam) builtins::inc_X_times_Y(u_inc, model_.lam->mask_w2_rs.at(o_.level));
      builtins::setval_X(state[isol_u], u_inc);
      builtins::setval_X(state[isol_p], exner_inc);
      return;
    }
    const SolverField &state_uv = state[isol_uv], &state_w = state[isol_w];
    const SolverField uvw_norm(rhs_u_.fs_ptr());
    builtins::X_times_Y(uvw_norm, o_.u_normalisation, o_.hb_lumped_inv);
    builtins::inc_a_times_X(o_.tau_u_dt_cp, uvw_norm);
    builtins::setval_c(state_uv, 0.0);
    for (const SolverField* f : std::initializer_list<const SolverField*>{&rhs_u_, &exner_inc, &uvw_norm})
      ops::exchange_if_dirty(*f);

    const FunctionSpace &w2 = rhs_u_.fs(), &w2h = state_uv.fs(), &w2v = state_w.fs(), &w3 = exner_inc.fs();
    const Mesh& mesh = w2.mesh();
    const auto lhs_h = state_uv.data(), lhs_v = state_w.data();
    const SConst rhs = rhs_u_.data(), p = exner_inc.data(), norm = uvw_norm.data();
    const SConstMatrix div = o_.div_star.matrix();
    const kernels::Dofmap maph = w2h.dofmap(), mapv = w2v.dofmap(), map1 = w2.dofmap(), map2 = w3.dofmap();
    const int nlayers = w2.nlayers();
    const bool lam = static_cast<bool>(model_.lam);
    if (lam) ops::exchange_if_dirty(model_.lam->mask_w2_rs.at(o_.level));
    const SConst mask = lam ? SConst(model_.lam->mask_w2_rs.at(o_.level).data()) : SConst(norm);
    psy::for_each_cell_coloured(
        "schur_backsub", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
          const int ij = cell * nlayers, i2 = map2(cell, 0);
          for (int df = 0; df < 4; ++df) {
            const int ih = maph(cell, df), i1 = map1(cell, df);
            for (int k = 0; k < nlayers; ++k) lhs_h(ih + k) = lhs_h(ih + k) + S(0.5) * rhs(i1 + k);
            for (int k = 0; k < nlayers; ++k) lhs_h(ih + k) = lhs_h(ih + k) + div(ij + k, df, 0) * p(i2 + k) * norm(i1 + k);
          }
          {
            const int iv = mapv(cell, 0), i1 = map1(cell, W2_B);
            for (int k = 0; k <= nlayers; ++k) lhs_v(iv + k) = rhs(i1 + k);
          }
          for (int df = 0; df < 2; ++df) {
            const int iv = mapv(cell, df), i1 = map1(cell, 4 + df);
            for (int k = 0; k < nlayers; ++k) lhs_v(iv + k) = lhs_v(iv + k) + div(ij + k, 4 + df, 0) * p(i2 + k) * norm(i1 + k);
          }
          lhs_v(mapv(cell, 0)) = 0;
          lhs_v(mapv(cell, 1) + nlayers - 1) = 0;
          if (lam) {
            for (int df = 0; df < 4; ++df) {
              const int ih = maph(cell, df), i1 = map1(cell, df);
              for (int k = 0; k < nlayers; ++k) lhs_h(ih + k) = lhs_h(ih + k) * mask(i1 + k);
            }
            for (int df = 0; df < 2; ++df) {
              const int iv = mapv(cell, df), i1 = map1(cell, 4 + df);
              for (int k = 0; k < nlayers; ++k) lhs_v(iv + k) = lhs_v(iv + k) * mask(i1 + k);
            }
          }
        });
    state_uv.set_dirty();
    state_w.set_dirty();
    builtins::setval_X(state[isol_p], exner_inc);
  }

  Model& model_;
  SiOperators& o_;
  IterativeSolverT<S>& pressure_solver_;
  SolverField rhs_u_;
  SVector pressure_b_, pressure_x_;
};

// ---------------------------------------------------------------------------
// Residuals of the nonlinear equations (port of rhs_alg_mod, default form)
// ---------------------------------------------------------------------------

// Port of pressure_gradient_p0_code: the pressure gradient and geopotential
// terms of the momentum equation for lowest-order elements; theta on a side
// face is the mean of the two cells there.
void pressure_gradient_p0(const Field& rhs, const Field& exner, const Field& geopotential, const Field& theta_v,
                          const r_def cp) {
  for (const Field* f : {&exner, &geopotential, &theta_v}) ops::exchange_if_dirty(*f);
  const FunctionSpace &w2 = rhs.fs(), &w3 = exner.fs(), &wt = theta_v.fs();
  const Mesh& mesh = w2.mesh();
  const StencilDofmap& st = wt.stencil_cross(1);
  const Kokkos::View<const int***> smap = st.dofmap;
  const Kokkos::View<const int*> stencil_size = st.local_size;
  const auto r = rhs.data();
  const kernels::ConstData ex = exner.data(), geo = geopotential.data(), tv = theta_v.data();
  const kernels::Dofmap map_w2 = w2.dofmap(), map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w2.nlayers();
  psy::for_each_cell_coloured(
      "pressure_gradient_p0", mesh, mesh.last_halo_cell(1), KOKKOS_LAMBDA(const int cell) {
        const r_def div_v[6] = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0};
        const int i3 = map_w3(cell, 0);
        if (stencil_size(cell) == 5)
          for (int df = 0; df < 4; ++df)
            for (int k = 0; k < nlayers; ++k) {
              const r_def theta_v_here = 0.5 * (tv(map_wt(cell, 0) + k) + tv(map_wt(cell, 1) + k));
              const r_def theta_v_next = 0.5 * (tv(smap(cell, df + 1, 0) + k) + tv(smap(cell, df + 1, 1) + k));
              const r_def theta_av = 0.5 * (theta_v_here + theta_v_next);
              const int i = map_w2(cell, df) + k;
              r(i) = r(i) + cp * theta_av * ex(i3 + k) * div_v[df] + geo(i3 + k) * div_v[df];
            }
        for (int df = 0; df < 2; ++df) {
          const int dfv = df + 4;
          for (int k = 0; k < nlayers; ++k) {
            const int i = map_w2(cell, dfv) + k;
            r(i) = r(i) + cp * tv(map_wt(cell, df) + k) * ex(i3 + k) * div_v[dfv] + geo(i3 + k) * div_v[dfv];
          }
        }
      });
  rhs.set_dirty();
}

// Port of rhs_sample_eos_code: how far the state is from satisfying the
// equation of state, at the W3 nodes.
void rhs_sample_eos(const Field& rhs_eos, const Field& exner, const Field& rho, const Field& theta,
                    const Field& moist_dyn_gas, const r_def kappa, const r_def rd, const r_def p_zero) {
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs();
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < w3.ndf(); ++df) nodes.push_back(w3.nodal_coords(df));
  const kernels::Basis w3_basis = w3.basis_at(nodes, false), wt_basis = wt.basis_at(nodes, false);
  const auto out = rhs_eos.data();
  const kernels::ConstData ex = exner.data(), rh = rho.data(), th = theta.data(), gas = moist_dyn_gas.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();
  const r_def p0_over_rd = p_zero / rd, onemk_over_k = (1.0 - kappa) / kappa;
  psy::for_each_cell(
      "rhs_sample_eos", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k) {
          for (int df3 = 0; df3 < ndf_w3; ++df3) out(map_w3(cell, df3) + k) = 0.0;
          for (int df = 0; df < ndf_w3; ++df) {
            r_def theta_vd_cell = 0.0, exner_cell = 0.0, rho_cell = 0.0;
            for (int dft = 0; dft < ndf_wt; ++dft) {
              const int i = map_wt(cell, dft) + k;
              theta_vd_cell = theta_vd_cell + (th(i) * gas(i)) * wt_basis(0, dft, df);
            }
            for (int df3 = 0; df3 < ndf_w3; ++df3) {
              exner_cell = exner_cell + ex(map_w3(cell, df3) + k) * w3_basis(0, df3, df);
              rho_cell = rho_cell + rh(map_w3(cell, df3) + k) * w3_basis(0, df3, df);
            }
            const int i = map_w3(cell, df) + k;
            out(i) = out(i) - (1.0 - (p0_over_rd * Kokkos::pow(exner_cell, onemk_over_k)) / (rho_cell * theta_vd_cell));
          }
        }
      });
  rhs_eos.set_dirty();
}

// Debugging aid (LFRIC_TRACE): a bit-exact hash of a field's owned values,
// the same as the instrumented Fortran's (XOR of each value's bits rotated
// left by its 1-based index mod 64).
void xh(const std::string& name, const Field& f) {
  if (!trace_enabled()) return;
  const auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.data());
  std::uint64_t h = 0;
  for (int i = 0; i < f.fs().last_dof_owned(); ++i) {
    std::uint64_t bits;
    std::memcpy(&bits, &d(i), sizeof bits);
    const int r = (i + 1) % 64;
    h ^= r == 0 ? bits : (bits << r) | (bits >> (64 - r));
  }
  char buf[32];
  std::snprintf(buf, sizeof buf, "%016llX", static_cast<unsigned long long>(h));
  log_event("DBG " + name + " " + buf);
  if (std::getenv("LFRIC_DUMP_XH")) {
    static std::map<std::string, int> nth;  // the n-th call of each name (one file per call)
    std::FILE* out = std::fopen(("p_" + name + "_" + std::to_string(++nth[name]) + ".bin").c_str(), "wb");
    std::fwrite(d.data(), sizeof(r_def), f.fs().last_dof_owned(), out);
    std::fclose(out);
  }
}

// Port of rhs_project_eos_code: the equation-of-state residual projected
// onto W3, 1 - p0 exner^((1-kappa)/kappa) / (rd rho theta_vd), with quadrature.
void rhs_project_eos(Model& model, const Field& rhs_eos, const Field& exner, const Field& rho, const Field& theta,
                     const Field& moist_dyn_gas, const kernels::QuadratureViews& q) {
  const Settings& s = model.settings;
  for (const Field* f : {&exner, &rho, &theta, &moist_dyn_gas}) ops::exchange_if_dirty(*f);
  const Coordinates& c = model.coordinates;
  const auto g = ops::make_geometry(c);
  const FunctionSpace &w3 = rhs_eos.fs(), &wt = theta.fs();
  const kernels::Basis basis_w3 = w3.basis_at(q.points, false), basis_wt = wt.basis_at(q.points, false);
  const kernels::Basis basis_chi = c.chi[0].fs().basis_at(q.points, false);
  const kernels::Basis diff_basis_chi = c.chi[0].fs().basis_at(q.points, true);
  const auto out = rhs_eos.data();
  const kernels::ConstData ex = exner.data(), rh = rho.data(), th = theta.data(), gas = moist_dyn_gas.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf(), nqp_h = q.nqp_h, nqp_v = q.nqp_v;
  const auto wh = q.wqp_h, wv = q.wqp_v;
  const r_def p0_over_rd = s.p_zero / s.rd, onemk_over_k = (1.0 - s.kappa) / s.kappa;
  if (ndf_w3 > kernels::max_ndf_local || ndf_wt > kernels::max_ndf_local)
    throw std::runtime_error("gungho_model port: rhs_project_eos: space too large");
  psy::for_each_cell(
      "rhs_project_eos", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        const int ipanel = static_cast<int>(g.panel_id(g.map_pid(cell, 0)));
        r_def chi1_e[kernels::max_ndf_chi], chi2_e[kernels::max_ndf_chi], chi3_e[kernels::max_ndf_chi];
        for (int k = 0; k < nlayers; ++k) {
          kernels::gather_chi(g, cell, k, chi1_e, chi2_e, chi3_e);
          r_def theta_vd_e[kernels::max_ndf_local], exner_e[kernels::max_ndf_local], rho_e[kernels::max_ndf_local];
          for (int df = 0; df < ndf_wt; ++df) theta_vd_e[df] = th(map_wt(cell, df) + k) * gas(map_wt(cell, df) + k);
          for (int df = 0; df < ndf_w3; ++df) {
            exner_e[df] = ex(map_w3(cell, df) + k);
            rho_e[df] = rh(map_w3(cell, df) + k);
            out(map_w3(cell, df) + k) = 0.0;
          }
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def jac[3][3], dj;
              coords::quadrature_coordinate_jacobian(g.transform, g.ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                    diff_basis_chi, p, jac, dj);
              r_def theta_vd_quad = 0.0;
              for (int df = 0; df < ndf_wt; ++df) theta_vd_quad = theta_vd_quad + theta_vd_e[df] * basis_wt(0, df, p);
              r_def exner_quad = 0.0, rho_quad = 0.0;
              for (int df = 0; df < ndf_w3; ++df) {
                exner_quad = exner_quad + exner_e[df] * basis_w3(0, df, p);
                rho_quad = rho_quad + rho_e[df] * basis_w3(0, df, p);
              }
              r_def eos = 1.0 - (p0_over_rd * Kokkos::pow(exner_quad, onemk_over_k)) / (rho_quad * theta_vd_quad);
              eos = wh(qp1) * wv(qp2) * dj * eos;
              for (int df = 0; df < ndf_w3; ++df)
                out(map_w3(cell, df) + k) = out(map_w3(cell, df) + k) - basis_w3(0, df, p) * eos;
            }
        }
      });
  rhs_eos.set_dirty();
}

// Port of rhs_general_alg (lowest order, no damping layer, no momentum
// equation): the path the Fortran takes for the projected equation of state.
void rhs_general_alg(Model& model, const Bundle& rhs, const r_def alpha_dt, const Bundle& base_state,
                     const Bundle& state, const bool compute_eos, const bool compute_rhs_t_d, const Operator& mm_vel) {
  const Settings& s = model.settings;
  FemConstants& c = *model.constants;
  const Field& geopotential = get_geopotential(model);
  const Field rhs_tmp(rhs[igh_u].fs_ptr(), "rhs_tmp");
  builtins::setval_c(rhs_tmp, 0.0);
  builtins::setval_c(rhs[igh_u], 0.0);
  builtins::setval_c(rhs[igh_t], 0.0);
  const kernels::QuadratureViews qr(QuadratureXYoZ(model.k_h + 2, model.k_h + 2, model.k_v + 2));  // element order + 2
  const QuadratureFace qrf(model.k_h + 2, model.k_v + 2);
  const Field exner_big_halo(state[igh_p].fs_ptr(), "exner_big_halo");
  builtins::setval_X(exner_big_halo, state[igh_p]);
  const ops::ThermodynamicState thermo_bd{exner_big_halo, state[igh_t], model.moist_dyn[gas_law],
                                          model.moist_dyn[total_mass]};
  const ops::ThermodynamicState thermo{state[igh_p], state[igh_t], model.moist_dyn[gas_law], model.moist_dyn[total_mass]};
  ops::pressure_gradient_bd(rhs_tmp, thermo_bd, s.cp, qrf);
  ops::hydrostatic(rhs_tmp, thermo, geopotential, s.cp, qr);
  ops::matrix_vector(rhs[igh_u], base_state[igh_u], mm_vel);
  if (s.si_momentum_equation) {
    // The vector-invariant momentum advection: grad(K) + curl(u) x u.
    if (!s.vector_invariant) throw std::runtime_error("SI advective form not supported");
    kinetic_energy_gradient(model, rhs_tmp, state[igh_u], qr);
    const Field vorticity(c.fs(s.vorticity_in_w1 ? FsKind::W1 : FsKind::W2), "vorticity");
    if (!s.vorticity_in_w1) throw std::runtime_error("gungho_model port: only vorticity_in_w1 is ported");
    compute_vorticity(model, vorticity, state[igh_u]);
    vorticity_advection(model, rhs_tmp, state[igh_u], vorticity, c.quadrature());  // qr_exact
  }
  if (s.rotating) ops::matrix_vector(rhs_tmp, state[igh_u], get_coriolis(model));
  builtins::inc_X_plus_bY(rhs[igh_u], alpha_dt, rhs_tmp);
  ops::enforce_bc(rhs[igh_u]);
  if (compute_rhs_t_d) {
    dg_inc_matrix_vector(rhs[igh_t], base_state[igh_t], c.mass_matrix(FsKind::Wtheta));
    builtins::setval_X(rhs[igh_d], base_state[igh_d]);
  } else {
    builtins::setval_c(rhs[igh_d], 0.0);
  }
  if (compute_eos) {
    const Field rhs_eos(rhs[igh_p].fs_ptr(), "rhs_eos");
    rhs_project_eos(model, rhs_eos, state[igh_p], state[igh_d], state[igh_t], model.moist_dyn[gas_law],
                    c.quadrature());  // qr_exact: element order + 3 points
    ops::dg_matrix_vector(rhs[igh_p], rhs_eos, c.inverse_mass_matrix_w3());
  } else {
    builtins::setval_c(rhs[igh_p], 0.0);
  }
}

// Port of rhs_default_alg: rhs = M base_state + alpha_dt (forcing terms
// evaluated at state), for wind, potential temperature and density, and the
// equation-of-state residual in the pressure slot.
// mm_vel: the W2 mass matrix to use (the damping-layer one when dlayer_rhs),
// or null for the plain one.
void rhs_alg(Model& model, const Bundle& rhs, const r_def alpha_dt, const Bundle& base_state, const Bundle& state,
             const bool compute_eos, const bool compute_rhs_t_d, const Operator* mm_vel_in = nullptr) {
  const Operator& mm_vel = mm_vel_in ? *mm_vel_in : model.constants->mass_matrix(FsKind::W2);
  const Settings& s = model.settings;
  // rhs_alg: the general form unless lowest order, no momentum equation and
  // the sampled equation of state.
  if (s.si_momentum_equation || s.eos_method != "sampled") {
    rhs_general_alg(model, rhs, alpha_dt, base_state, state, compute_eos, compute_rhs_t_d, mm_vel);
    return;
  }
  FemConstants& c = *model.constants;
  const Field& geopotential = get_geopotential(model);
  const Field rhs_u(rhs[igh_u].fs_ptr());
  builtins::setval_c(rhs_u, 0.0);
  builtins::setval_c(rhs[igh_u], 0.0);
  builtins::setval_c(rhs[igh_t], 0.0);
  if (s.rotating) ops::matrix_vector(rhs_u, state[igh_u], get_coriolis(model));

  const Field theta_v(state[igh_t].fs_ptr());
  builtins::X_times_Y(theta_v, state[igh_t], model.moist_dyn[gas_law]);
  builtins::inc_X_divideby_Y(theta_v, model.moist_dyn[total_mass]);
  pressure_gradient_p0(rhs_u, state[igh_p], geopotential, theta_v, s.cp);
  ops::matrix_vector(rhs[igh_u], base_state[igh_u], mm_vel);
  builtins::inc_X_plus_bY(rhs[igh_u], alpha_dt, rhs_u);
  ops::enforce_bc(rhs[igh_u]);

  if (compute_rhs_t_d) {
    dg_inc_matrix_vector(rhs[igh_t], base_state[igh_t], c.mass_matrix(FsKind::Wtheta));
    builtins::setval_X(rhs[igh_d], base_state[igh_d]);
  } else {
    builtins::setval_c(rhs[igh_d], 0.0);
  }
  if (compute_eos)
    rhs_sample_eos(rhs[igh_p], state[igh_p], state[igh_d], state[igh_t], model.moist_dyn[gas_law], s.kappa, s.rd,
                   s.p_zero);
  else
    builtins::setval_c(rhs[igh_p], 0.0);
}

// Port of derive_exner_from_eos (sample_eos_pressure_code): Exner pressure
// from density and potential temperature, at the W3 nodes.
void derive_exner_from_eos(Model& model, const Bundle& state) {
  const Settings& s = model.settings;
  const Field &exner = state[igh_p], &rho = state[igh_d], &theta = state[igh_t], &moist = model.moist_dyn[gas_law];
  const FunctionSpace &w3 = exner.fs(), &wt = theta.fs();
  std::vector<std::array<r_def, 3>> nodes;
  for (int df = 0; df < w3.ndf(); ++df) nodes.push_back(w3.nodal_coords(df));
  const kernels::Basis w3_basis = w3.basis_at(nodes, false), wt_basis = wt.basis_at(nodes, false);
  const auto ex = exner.data();
  const kernels::ConstData rh = rho.data(), th = theta.data(), gas = moist.data();
  const kernels::Dofmap map_w3 = w3.dofmap(), map_wt = wt.dofmap();
  const int nlayers = w3.nlayers(), ndf_w3 = w3.ndf(), ndf_wt = wt.ndf();
  const r_def rd = s.rd, p_zero = s.p_zero, exponent = s.kappa / (1.0 - s.kappa);
  psy::for_each_cell(
      "sample_eos_pressure", w3.mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        for (int k = 0; k < nlayers; ++k)
          for (int df = 0; df < ndf_w3; ++df) {
            r_def rho_cell = 0.0, theta_vd_cell = 0.0;
            for (int df3 = 0; df3 < ndf_w3; ++df3) rho_cell = rho_cell + rh(map_w3(cell, df3) + k) * w3_basis(0, df3, df);
            for (int dft = 0; dft < ndf_wt; ++dft) {
              const int i = map_wt(cell, dft) + k;
              theta_vd_cell = theta_vd_cell + (th(i) * gas(i)) * wt_basis(0, dft, df);
            }
            ex(map_w3(cell, df) + k) = Kokkos::pow(rd * rho_cell * theta_vd_cell / p_zero, exponent);
          }
      });
  exner.set_dirty();
}

// ---------------------------------------------------------------------------
// The time step
// ---------------------------------------------------------------------------

// gungho_transport_control_alg's moisture diagnostics in its last outer
// iteration: the dry mass of the transported density rho_d_n + increment.
void after_transport_diag(Model& model, const Field& rho_d_n, const Field& rho_inc) {
  const Field rho_d_np1(rho_d_n.fs_ptr(), "rho_d_np1");
  builtins::X_plus_Y(rho_d_np1, rho_d_n, rho_inc);
  moisture_conservation(model, rho_d_np1, "After transport");
}

// The operators and solvers of one semi-implicit stepper (LFRic keys them by
// the stepper: siqn, or the TR and BDF2 stages of TR-BDF2).
struct SiStage {
  SiStepper stepper;
  std::vector<SiOperators> levels;  // one per multigrid level; levels[0] is the prime mesh
  SiOperators& ops() { return levels[0]; }
  std::unique_ptr<PressureOperator> pressure_operator;
  std::unique_ptr<PressurePreconditioner> pressure_preconditioner;
  std::unique_ptr<PressureDiagPreconditioner> pressure_diag_preconditioner;
  std::unique_ptr<MultigridPreconditioner> multigrid_preconditioner;
  std::unique_ptr<IterativeSolverT<S>> pressure_solver;
  std::unique_ptr<MixedSchurPreconditioner> mixed_preconditioner;
  std::unique_ptr<MixedOperator> mixed_operator;
  std::unique_ptr<IterativeSolverT<S>> mixed_solver;

  SiStage(Model& model, const SiStepper stepper_in) : stepper(stepper_in) {
    const Settings& s = model.settings;
    create_si_operators(model, levels, stepper);

    // semi_implicit_solver_alg_init: the pressure solver inside the
    // preconditioner of the mixed solver.
    log_event("SI solver built with " + std::to_string(8 * sizeof(S)) + "-bit real numbers");
    pressure_operator = std::make_unique<PressureOperator>(model, ops());
    log_event("create_pressure_preconditioner: starting");
    // The multigrid preconditioner builds the finest level's tridiagonal
    // preconditioner first, then the coarser levels' operators.
    PreconditionerT<S>* pressure_prec = nullptr;
    if (s.si.pressure_preconditioner == "diagonal") {
      pressure_diag_preconditioner = std::make_unique<PressureDiagPreconditioner>(model);
      pressure_prec = pressure_diag_preconditioner.get();
    } else {
      pressure_preconditioner = std::make_unique<PressurePreconditioner>(ops());
      pressure_prec = pressure_preconditioner.get();
    }
    if (s.si.pressure_preconditioner == "multigrid") {
      multigrid_preconditioner =
          std::make_unique<MultigridPreconditioner>(model, levels, *pressure_operator, *pressure_preconditioner);
      pressure_prec = multigrid_preconditioner.get();
    }
    log_event("create_pressure_preconditioner: done");
    log_event("create_pressure_solver: starting");
    if (s.si.pressure_method == "bicgstab")
      pressure_solver = std::make_unique<BiCGStabT<S>>(
          *pressure_operator, *pressure_prec, s.si.si_pressure_tolerance, s.si.si_pressure_a_tol,
          s.si.si_pressure_maximum_iterations, s.si.pressure_monitor_convergence, s.si.pressure_fail_on_non_converged);
    else if (s.si.pressure_method == "prec_only")
      pressure_solver =
          std::make_unique<PreconditionOnlyT<S>>(*pressure_operator, *pressure_prec, s.si.pressure_monitor_convergence);
    else
      throw std::runtime_error("gungho_model port: pressure solver '" + s.si.pressure_method + "' is not ported");
    log_event("create_pressure_solver: done");
    log_event("create_mixed_preconditioner: starting");
    if (s.si.si_preconditioner != "pressure")
      throw std::runtime_error("gungho_model port: mixed preconditioner '" + s.si.si_preconditioner + "' is not ported");
    mixed_preconditioner = std::make_unique<MixedSchurPreconditioner>(model, ops(), *pressure_solver);
    log_event("create_mixed_preconditioner: done");
    log_event("create_mixed_solver: starting");
    mixed_operator = std::make_unique<MixedOperator>(model, ops());
    if (s.si.si_method != "block_gcr")
      throw std::runtime_error("gungho_model port: mixed solver '" + s.si.si_method + "' is not ported");
    mixed_solver = std::make_unique<BlockGCRT<S>>(*mixed_operator, *mixed_preconditioner, s.si.gcrk,
                                                   s.si.si_tolerance, s.si.mixed_solver_a_tol,
                                                   s.si.si_maximum_iterations, s.si.monitor_convergence,
                                                   s.si.fail_on_non_converged);
    log_event("create_mixed_solver: done");
  }
};

// Port of semi_implicit_solver_alg_step: solve the linear system for the
// increments and add them to the state. rhs_np1_ is overwritten.
void solver_step(Model& model, SiStage& st, const Bundle& state, const Bundle& rhs, const bool first_iteration,
               const Field& dry_flux) {
  const S const_u = st.ops().tau_u_dt_cp, const_t = st.ops().tau_t_dt;
  const Field& u_normalisation = get_w2_normalisation(model, st.ops());
  const SolverField& mt_lumped_inv = get_wtheta_normalisation_r_solver(model, st.ops());
  const bool analytic = model.settings.si.eliminate_variables == "analytic";
  builtins::inc_X_times_Y(rhs[igh_u], u_normalisation);
  if (analytic) {
    // The theta residual is inverted with the full Wtheta mass matrix.
    const Field rhs_rdef(rhs[igh_t].fs_ptr(), "rhs_rdef");
    builtins::setval_X(rhs_rdef, rhs[igh_t]);
    mass_matrix_solver_alg(*model.constants, model.settings.solver, rhs[igh_t], rhs_rdef);
  } else {
    builtins::inc_X_times_Y(rhs[igh_t], get_mm_wtheta_lumped_inv(model));
  }

  if (Logger::instance().at_level(LogLevel::Debug)) {
    const auto residual = [&](const char* label, const Field& f) {
      log_event(std::string(label) + fortran_e(std::sqrt(builtins::X_innerproduct_X(f)), 16, 8), LogLevel::Debug);
    };
    residual("Residual in momentum equation:  ", rhs[igh_u]);
    residual("Residual in energy equation:    ", rhs[igh_t]);
    residual("Residual in continuity equation:", rhs[igh_d]);
    residual("Residual in equation of state:  ", rhs[igh_p]);
  }

  std::array<SolverField, bundle_size> rhs_rsol;
  for (int i = 0; i < bundle_size; ++i) rhs_rsol[i] = SolverField(rhs[i].fs_ptr());
  builtins::setval_c(rhs_rsol[igh_u], 0.0);
  for (int i = 0; i < bundle_size; ++i) builtins::real_to_real_X(rhs_rsol[i], rhs[i]);

  if (first_iteration) {
    // Eliminate density and potential temperature: fold their residuals
    // into those of pressure and wind.
    dg_inc_matrix_vector(rhs_rsol[igh_p], rhs_rsol[igh_d], st.ops().m3_rho_star);
    dg_inc_matrix_vector(rhs_rsol[igh_p], rhs_rsol[igh_t], st.ops().p3theta);
    if (analytic) {
      const SolverField rhs_tmp(rhs_rsol[igh_u].fs_ptr());
      builtins::setval_c(rhs_tmp, 0.0);
      ops::matrix_vector(rhs_tmp, rhs_rsol[igh_t], st.ops().eliminated_q2t);
      builtins::inc_X_plus_bY(rhs_rsol[igh_u], const_u, rhs_tmp);
      ops::enforce_bc(rhs_rsol[igh_u]);
    } else {
    const SolverField rhs_tmp(rhs_rsol[igh_u].fs_ptr());
    builtins::setval_c(rhs_tmp, 0.0);
    ops::matrix_vector(rhs_tmp, rhs_rsol[igh_t], st.ops().p2theta);
    {
      const auto xd = rhs_tmp.data();
      const SConst yd = st.ops().u_normalisation.data();
      psy::for_each_dof(
          "inc_aX_times_Y", rhs_tmp.fs().last_dof_annexed(), KOKKOS_LAMBDA(const int df) { xd(df) = const_u * xd(df) * yd(df); });
      rhs_tmp.set_dirty();
    }
    builtins::inc_X_plus_Y(rhs_rsol[igh_u], rhs_tmp);
    ops::enforce_bc(rhs_rsol[igh_u]);
    }
  }

  trace_solver_field("elim_rhs_u", rhs_rsol[igh_u]);
  trace_solver_field("elim_rhs_p", rhs_rsol[igh_p]);
  log_event("Gungho: mixed solve:", LogLevel::Debug);
  const bool split = model.settings.si.split_w;
  const auto w2h = model.fs(FsKind::W2H), w2v = model.fs(FsKind::W2V);
  const auto make_vector = [&]() {
    return split ? SVector({SolverField(w2h), SolverField(rhs[igh_p].fs_ptr()), SolverField(w2v)})
                 : SVector({SolverField(rhs[igh_u].fs_ptr()), SolverField(rhs[igh_p].fs_ptr())});
  };
  const SVector vector_inc = make_vector(), vector_rhs = make_vector();
  if (split) {
    builtins::setval_c(vector_rhs[isol_uv], 0.0);
    builtins::setval_c(vector_rhs[isol_w], 0.0);
    split_w2_field(vector_rhs[isol_uv], vector_rhs[isol_w], rhs_rsol[igh_u]);
  } else {
    builtins::setval_X(vector_rhs[isol_u], rhs_rsol[igh_u]);
  }
  builtins::setval_X(vector_rhs[isol_p], rhs_rsol[igh_p]);
  vector_inc.set_scalar(0.0);
  st.mixed_solver->apply(vector_inc, vector_rhs);

  const SolverField& inc_exner = vector_inc[isol_p];
  log_field_minmax(LogLevel::Debug, "exner_inc", inc_exner);
  const SolverField inc_uvw(rhs_rsol[igh_u].fs_ptr());
  if (split) {
    combine_w2_field(inc_uvw, vector_inc[isol_uv], vector_inc[isol_w]);
    log_field_minmax(LogLevel::Debug, "uv_inc", vector_inc[isol_uv]);
    log_field_minmax(LogLevel::Debug, "w_inc", vector_inc[isol_w]);
  } else {
    builtins::setval_X(inc_uvw, vector_inc[isol_u]);
    log_field_minmax(LogLevel::Debug, "uvw_inc", inc_uvw);
  }

  // Density increment from the continuity equation.
  const SolverField inc_theta(rhs_rsol[igh_t].fs_ptr()), inc_rho(rhs_rsol[igh_d].fs_ptr());
  const SolverField div_u(rhs_rsol[igh_p].fs_ptr()), f_star(rhs_rsol[igh_u].fs_ptr());
  builtins::X_times_Y(f_star, st.ops().rho_at_u, inc_uvw);
  ops::dg_matrix_vector(div_u, f_star, model.constants->im3_div_r_solver());
  builtins::aX_plus_Y(inc_rho, -st.ops().tau_r_dt, div_u, rhs_rsol[igh_d]);
  if (dry_flux.is_initialised()) {
    // The dry mass flux of the solve, for solver_moisture_conservation.
    const Field f_star_rdef(dry_flux.fs_ptr(), "f_star_rdef");
    builtins::real_to_real_X(f_star_rdef, f_star);
    builtins::inc_X_plus_bY(dry_flux, static_cast<r_def>(st.ops().tau_r_dt), f_star_rdef);
  }

  // Potential temperature increment from the thermodynamic equation.
  const SolverField rhs_tmp(rhs_rsol[igh_t].fs_ptr());
  builtins::setval_c(rhs_tmp, 0.0);
  dg_inc_matrix_vector(rhs_tmp, inc_uvw, st.ops().ptheta2);
  builtins::inc_a_times_X(const_t, rhs_tmp);
  if (analytic) {
    const Field rhs_rdef(rhs[igh_t].fs_ptr(), "rhs_rdef"), inc_theta_rdef(state[igh_t].fs_ptr(), "inc_theta");
    builtins::real_to_real_X(rhs_rdef, rhs_tmp);
    mass_matrix_solver_alg(*model.constants, model.settings.solver, inc_theta_rdef, rhs_rdef);
    builtins::real_to_real_X(rhs_tmp, inc_theta_rdef);
  } else {
    builtins::inc_X_times_Y(rhs_tmp, mt_lumped_inv);
  }
  builtins::X_minus_Y(inc_theta, rhs_rsol[igh_t], rhs_tmp);

  const auto add_increment = [](const Field& state, const SolverField& inc) {
    const Field inc_rdef(state.fs_ptr());
    builtins::real_to_real_X(inc_rdef, inc);
    builtins::inc_X_plus_Y(state, inc_rdef);
  };
  add_increment(state[igh_u], inc_uvw);
  add_increment(state[igh_p], inc_exner);
  add_increment(state[igh_t], inc_theta);
  add_increment(state[igh_d], inc_rho);
}


// The density predictor of predictors_alg: rho is scaled by
// 1 - beta dt (M3^-1 div u_n), capped to 1 -/+ cap_density_predictor.
void density_predictor(Model& model, const Field& rho, const Field& wind, const double beta_dt) {
  const double cap = model.settings.transport.cap_density_predictor;
  const Field divergence(rho.fs_ptr(), "divergence");
  const Field div_factor(rho.fs_ptr(), "div_factor");
  ops::dg_matrix_vector(divergence, wind, model.constants->im3_div());
  builtins::setval_c(div_factor, 1.0);
  builtins::inc_X_minus_bY(div_factor, beta_dt, divergence);
  builtins::inc_max_aX(1.0 - cap, div_factor);
  builtins::inc_min_aX(1.0 + cap, div_factor);
  builtins::inc_X_times_Y(rho, div_factor);
}

class SemiImplicitTimestep : public TimestepMethod {
 public:
  explicit SemiImplicitTimestep(Model& model) {
    const Settings& s = model.settings;
    // (the predictor and guess_np1 are read by the wave-dynamics branches only)
    if ((s.use_wavedynamics && s.si.guess_np1) || s.limit_cfl)
      throw std::runtime_error("gungho_model port: this combination of semi-implicit options is not ported");
    if (!s.use_wavedynamics && !s.use_physics)
      throw std::runtime_error("gungho_model: use_wavedynamics and use_physics are both off");
    if (!s.si.split_w && (model.k_h == 0 && model.k_v == 0)) throw std::runtime_error("gungho_model port: split_w = .false. is ported at higher order only");
    if (static_cast<int>(s.inner_iterations_si.size()) < s.outer_iterations)
      throw std::runtime_error("inner_iterations_si needs a value for each outer iteration");

    state_[igh_u] = Field(model.u.fs_ptr());
    state_[igh_t] = Field(model.theta.fs_ptr());
    state_[igh_d] = Field(model.rho.fs_ptr());
    state_[igh_p] = Field(model.exner.fs_ptr());
    for (Bundle* b : {&state_n_, &state_after_slow_, &advected_state_, &rhs_n_, &rhs_np1_, &rhs_adv_, &rhs_phys_})
      *b = clone_bundle(state_);
    if (s.lam.on) rhs_lbc_ = clone_bundle(state_);
    dtheta_ = Field(model.theta.fs_ptr());
    du_ = Field(model.u.fs_ptr(), "du");
    builtins::setval_c(dtheta_, 0.0);
    builtins::setval_c(du_, 0.0);
    for (const Field& f : rhs_phys_) builtins::setval_c(f, 0.0);
    if (s.use_wavedynamics) stage_ = std::make_unique<SiStage>(model, SiStepper::siqn);
    log_event("semi_implicit_timestep: initialised timestepping algorithm");
  }

  // The step without wave dynamics (use_wavedynamics = .false.): slow
  // physics, then in each outer iteration the fast physics from the state
  // after slow physics, whose increments are added to it.
  void step_physics_only(Model& model) {
    const Settings& s = model.settings;
    ++timestep_;
    builtins::setval_X(state_[igh_u], model.u);
    builtins::setval_X(state_[igh_t], model.theta);
    builtins::setval_X(state_[igh_d], model.rho);
    builtins::setval_X(state_[igh_p], model.exner);
    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(state_n_[i], state_[i]);
    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(state_after_slow_[i], state_[i]);
    const bool moist = s.moisture_formulation != "dry";
    if (moist) {
      if (!mr_after_slow_[0].is_initialised())
        for (int i = 0; i < nummr; ++i) mr_after_slow_[i] = Field(model.mr[i].fs_ptr(), "mr_after_slow");
      for (int i = 0; i < nummr; ++i) builtins::setval_X(mr_after_slow_[i], model.mr[i]);
    }
    slow_physics(model, du_, dtheta_, mr_after_slow_);
    builtins::inc_X_plus_Y(state_after_slow_[igh_t], dtheta_);
    builtins::inc_X_plus_Y(state_after_slow_[igh_u], du_);
    for (int outer = 1; outer <= s.outer_iterations; ++outer) {
      if (moist)
        for (int i = 0; i < nummr; ++i) builtins::setval_X(model.mr[i], mr_after_slow_[i]);
      calc_phys_predictors_no_dynamics(model, state_after_slow_);
      fast_physics(model, du_, dtheta_);
      builtins::X_plus_Y(state_[igh_t], state_after_slow_[igh_t], dtheta_);
      builtins::X_plus_Y(state_[igh_u], state_after_slow_[igh_u], du_);
    }
    if (s.physics.um_physics && s.physics.cloud == "um") {
      // cld_alg: the end-of-step cloud update (PC2 pressure forcing and initiation)
      if (!dtheta_cld_.is_initialised()) {
        dtheta_cld_ = Field(model.theta.fs_ptr(), "dtheta_cld");
        builtins::setval_c(dtheta_cld_, 0.0);
      }
      model.atm->cloud_update(state_[igh_t], state_[igh_p], state_n_[igh_t], dtheta_cld_);
      builtins::inc_X_plus_Y(state_[igh_t], dtheta_cld_);
    }
    if (s.smagorinsky.on) smagorinsky_mixing(model, state_[igh_t], state_[igh_u], state_[igh_d], s.dt);
    if (s.viscosity) apply_viscosity(model, state_[igh_t], state_[igh_u], s.viscosity_mu, s.dt);
    if (moist) moist_dyn_factors(model);
    builtins::setval_X(model.u, state_[igh_u]);
    builtins::setval_X(model.theta, state_[igh_t]);
    builtins::setval_X(model.rho, state_[igh_d]);
    builtins::setval_X(model.exner, state_[igh_p]);
    map_physics_fields(model);
  }

  void step(Model& model) override {
    const Settings& s = model.settings;
    if (!s.use_wavedynamics) {
      step_physics_only(model);
      return;
    }
    FemConstants& c = *model.constants;
    ++timestep_;
    const r_def dt = s.dt;

    builtins::setval_X(state_[igh_u], model.u);
    builtins::setval_X(state_[igh_t], model.theta);
    builtins::setval_X(state_[igh_d], model.rho);
    builtins::setval_X(state_[igh_p], model.exner);

    // The reference state the linear system is built about is refreshed
    // every reference_reset_time.
    const int reference_reset_freq = static_cast<int>(std::lround(s.si.reference_reset_time / dt));
    if ((timestep_ - 1) % reference_reset_freq == 0) {
      compute_si_operators_common(model, stage_->levels, state_[igh_t], state_[igh_d], state_[igh_p]);
      compute_helmholtz_operators(model, stage_->levels);
    }
    const r_def varalpha = s.alpha, varbeta = 1.0 - varalpha;

    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(state_n_[i], state_[i]);
    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(state_after_slow_[i], state_[i]);
    const bool moist = s.moisture_formulation != "dry";
    if (moist) {
      // mr_after_slow (no physics: the mixing ratios at the start of the step)
      if (!mr_after_slow_[0].is_initialised())
        for (int i = 0; i < nummr; ++i) mr_after_slow_[i] = Field(model.mr[i].fs_ptr(), "mr_after_slow");
      for (int i = 0; i < nummr; ++i) builtins::setval_X(mr_after_slow_[i], model.mr[i]);
    }
    if (s.use_physics) {
      slow_physics(model, du_, dtheta_, mr_after_slow_);
      // update_from_slow_physics
      builtins::inc_X_plus_Y(state_after_slow_[igh_t], dtheta_);
      builtins::inc_X_plus_Y(state_after_slow_[igh_u], du_);
    }

    // The explicit part of the step, from the state at its start.
    rhs_alg(model, rhs_n_, varbeta * dt, state_after_slow_, state_n_, false, true);
    if (trace_enabled()) for (int i = 0; i < bundle_size; ++i) xh("rhsn_" + std::to_string(i + 1), rhs_n_[i]);
    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(advected_state_[i], state_after_slow_[i]);
    // predictors_alg: the wind that is advected includes the explicit forcing.
    if (!s.si_momentum_equation) {
      if (s.horizontal_transport_predictor) hori_mass_matrix_solver_alg(model, advected_state_[igh_u], rhs_n_[igh_u], &advected_state_[igh_u]);
      else mass_matrix_solver_alg(c, s.solver, advected_state_[igh_u], rhs_n_[igh_u]);
    }
    if (s.transport.use_density_predictor) density_predictor(model, advected_state_[igh_d], state_n_[igh_u], varbeta * dt);
    if (trace_enabled()) for (int i = 0; i < bundle_size; ++i) xh("pred_" + std::to_string(i + 1), advected_state_[i]);

    const Operator* mm_vel_np1 = s.dlayer_on ? &get_mm_w2_dl(model, stage_->levels[0]) : nullptr;  // dlayer_rhs
    const bool moist_correction = moist && s.solver_moisture_conservation;
    const bool cheap_update = s.transport.cheap_update;
    if (cheap_update) {
      if (!wind_prev_.is_initialised()) {
        wind_prev_ = Field(model.u.fs_ptr(), "wind_prev");
        adv_inc_prev_ = clone_bundle(state_);
      }
      builtins::setval_X(wind_prev_, state_[igh_u]);
    }
    if (moist_correction && !dry_flux_.is_initialised()) dry_flux_ = Field(model.u.fs_ptr(), "dry_flux_solver");
    for (int outer = 1; outer <= s.outer_iterations; ++outer) {
      if (moist_correction) builtins::setval_c(dry_flux_, 0.0);
      xh("st0_u", state_[igh_u]);
      xh("st0_t", state_[igh_t]);
      xh("st0_d", state_[igh_d]);
      xh("st0_p", state_[igh_p]);
      xh("adv_u", advected_state_[igh_u]);
      xh("adv_t", advected_state_[igh_t]);
      xh("adv_d", advected_state_[igh_d]);
      const TransportOuterState outer_state{outer, cheap_update ? &adv_inc_prev_ : nullptr,
                                            cheap_update ? &wind_prev_ : nullptr, &state_after_slow_[igh_d],
                                            make_tracer_hook(model, outer, Stepper::siqn)};
      gungho_transport_control_alg(model, rhs_adv_, advected_state_, state_[igh_u], state_n_[igh_u], Stepper::siqn,
                                   moist ? &model.mr : nullptr, moist ? &mr_after_slow_ : nullptr, &outer_state);
      if (cheap_update && outer < s.outer_iterations) {
        // The cheap transport update: keep the increments, and advance the
        // state the next outer iteration transports by them.
        for (int i = 0; i < bundle_size; ++i) builtins::setval_X(adv_inc_prev_[i], rhs_adv_[i]);
        mass_matrix_solver_alg(c, s.solver, du_, rhs_adv_[igh_u]);
        builtins::inc_X_plus_Y(advected_state_[igh_d], rhs_adv_[igh_d]);
        builtins::inc_X_plus_Y(advected_state_[igh_t], rhs_adv_[igh_t]);
        builtins::inc_X_plus_Y(advected_state_[igh_u], du_);
        builtins::setval_X(wind_prev_, state_[igh_u]);
      }
      if (s.use_physics && s.physics.write_conservation_diag && outer == s.outer_iterations)
        after_transport_diag(model, state_after_slow_[igh_d], rhs_adv_[igh_d]);
      if (trace_enabled()) for (int i = 0; i < bundle_size; ++i) xh("adv_o" + std::to_string(outer) + "_" + std::to_string(i + 1), rhs_adv_[i]);
      if (trace_enabled()) for (int i = 0; i < bundle_size; ++i) xh("advst_o" + std::to_string(outer) + "_" + std::to_string(i + 1), advected_state_[i]);
      xh("tr_u", rhs_adv_[igh_u]);
      xh("tr_t", rhs_adv_[igh_t]);
      xh("tr_d", rhs_adv_[igh_d]);
      if (moist) xh("tr_mv", model.mr[0]);
      // The theta increment in weak form.
      builtins::setval_X(dtheta_, rhs_adv_[igh_t]);
      builtins::setval_c(rhs_adv_[igh_t], 0.0);
      dg_inc_matrix_vector(rhs_adv_[igh_t], dtheta_, c.mass_matrix(FsKind::Wtheta));

      rhs_alg(model, rhs_np1_, -varalpha * dt, state_, state_, true, true, mm_vel_np1);

      if (s.use_physics) {
        calc_phys_predictors(model, rhs_np1_, rhs_adv_, rhs_n_, state_);
        fast_physics(model, du_, dtheta_);
        // update_rhs_phys_from_fast_physics: the increments in weak form.
        for (const Field& f : rhs_phys_) builtins::setval_c(f, 0.0);
        dg_inc_matrix_vector(rhs_phys_[igh_t], dtheta_, c.mass_matrix(FsKind::Wtheta));
        ops::matrix_vector(rhs_phys_[igh_u], du_, c.mass_matrix(FsKind::W2));
        ops::enforce_bc(rhs_phys_[igh_u]);
      }

      for (int inner = 1; inner <= s.inner_iterations_si[outer - 1]; ++inner) {
        char line[64];
        std::snprintf(line, sizeof line, "loop indices (o, i): %3d%3d", outer, inner);
        log_event(line);
        if (inner > 1) rhs_alg(model, rhs_np1_, -varalpha * dt, state_, state_, true, false, mm_vel_np1);
        if (trace_enabled())
          for (int i = 0; i < bundle_size; ++i)
            xh("rhsnp1_o" + std::to_string(outer) + "i" + std::to_string(inner) + "_" + std::to_string(i + 1), rhs_np1_[i]);

        const bool lam = s.lam.on;
        if (lam && inner == 1 && outer == 1) {
          // The LAM's boundary wind and its right-hand side.
          lam_solver_lbc(model, state_[igh_u]);
          if (s.rotating) throw std::runtime_error("gungho_model port: rotating limited-area models are not ported");
          const Field rho_at_u(model.fs(FsKind::W2), "rho_at_u");
          builtins::real_to_real_X(rho_at_u, stage_->levels[0].rho_at_u);
          calc_rhs_lbc(model, rhs_lbc_, stage_->levels[0].mm_w2_dl, rho_at_u);
        }

        // Residual: (start of step + advection + physics) - (latest estimate).
        for (int i = 0; i < bundle_size; ++i) builtins::aX_plus_Y(rhs_np1_[i], -1.0, rhs_np1_[i], rhs_n_[i]);
        for (int i = 0; i < bundle_size; ++i) builtins::X_plus_Y(rhs_np1_[i], rhs_np1_[i], rhs_adv_[i]);
        for (int i = 0; i < bundle_size; ++i) builtins::X_plus_Y(rhs_np1_[i], rhs_np1_[i], rhs_phys_[i]);
        if (lam) {
          if (inner == 1 && outer == 1)
            for (int i = 0; i < bundle_size; ++i) builtins::X_plus_Y(rhs_np1_[i], rhs_np1_[i], rhs_lbc_[i]);
          apply_mask_rhs(model, rhs_np1_);
        }
        if (inner > 1) {
          builtins::setval_c(rhs_np1_[igh_d], 0.0);
          builtins::setval_c(rhs_np1_[igh_t], 0.0);
        }
        xh("rhs_u", rhs_np1_[igh_u]);
        xh("rhs_t", rhs_np1_[igh_t]);
        xh("rhs_d", rhs_np1_[igh_d]);
        xh("rhs_p", rhs_np1_[igh_p]);
        xh("st_u", state_[igh_u]);
        xh("st_t", state_[igh_t]);
        xh("st_d", state_[igh_d]);
        xh("st_p", state_[igh_p]);
        if (moist) {
          xh("st_gas", model.moist_dyn[gas_law]);
          xh("st_tot", model.moist_dyn[total_mass]);
          xh("st_mv", model.mr[0]);
        }
        solver_step(model, *stage_, state_, rhs_np1_, inner == 1, dry_flux_);
        if (moist && !s.si.guess_np1) moist_dyn_factors(model);
        trace("si_u", state_[igh_u]);
        trace("si_t", state_[igh_t]);
        trace("si_d", state_[igh_d]);
        trace("si_p", state_[igh_p]);
        if (moist) {
          trace("si_gas", model.moist_dyn[gas_law]);
          trace("si_tot", model.moist_dyn[total_mass]);
          trace("si_mv", model.mr[0]);
        }
        if (s.exner_from_eos) derive_exner_from_eos(model, state_);
        if (lam) {
          const std::string& bf = s.lam.blend_frequency;
          if (bf == "inner" || (bf == "outer" && inner == s.inner_iterations_si[outer - 1]) ||
              (bf == "final" && inner == s.inner_iterations_si[s.outer_iterations - 1] && outer == s.outer_iterations))
            lam_blend_lbc(model, state_[igh_u], state_[igh_p], state_[igh_d], state_[igh_t]);
        }
      }
      if (moist_correction && outer == s.outer_iterations) {
        const Field rho_star(state_[igh_d].fs_ptr(), "rho_star");
        builtins::X_plus_Y(rho_star, rhs_adv_[igh_d], state_n_[igh_d]);
        solver_moist_correction(model, model.mr, state_[igh_d], rho_star, dry_flux_);
      }
    }

    if (trace_enabled()) for (int i = 0; i < bundle_size; ++i) xh("fin_" + std::to_string(i + 1), state_[i]);
    // mixing_alg: Smagorinsky mixing, then viscosity.
    if (s.smagorinsky.on) smagorinsky_mixing(model, state_[igh_t], state_[igh_u], state_[igh_d], dt);
    if (s.viscosity) apply_viscosity(model, state_[igh_t], state_[igh_u], s.viscosity_mu, dt);
    if (s.use_physics && s.physics.um_physics && s.physics.cloud == "um") {
      // cld_alg: the end-of-step cloud update (PC2 pressure forcing and initiation)
      if (!dtheta_cld_.is_initialised()) {
        dtheta_cld_ = Field(model.theta.fs_ptr(), "dtheta_cld");
        builtins::setval_c(dtheta_cld_, 0.0);
      }
      model.atm->cloud_update(state_[igh_t], state_[igh_p], state_n_[igh_t], dtheta_cld_);
      builtins::inc_X_plus_Y(state_[igh_t], dtheta_cld_);
    }
    // The moisture factors from the mixing ratios at the end of the step.
    if (moist) moist_dyn_factors(model);
    builtins::setval_X(model.u, state_[igh_u]);
    builtins::setval_X(model.theta, state_[igh_t]);
    builtins::setval_X(model.rho, state_[igh_d]);
    builtins::setval_X(model.exner, state_[igh_p]);
    if (s.use_physics) map_physics_fields(model);
  }

 private:
  Bundle state_, state_n_, state_after_slow_, advected_state_, rhs_n_, rhs_np1_, rhs_adv_, rhs_phys_;
  Bundle adv_inc_prev_;  // cheap_update: the previous outer iteration's transport increments
  Bundle rhs_lbc_;       // limited area: the right-hand side of the boundary conditions
  Field wind_prev_;      // cheap_update: the wind of the latest transport
  std::array<Field, nummr> mr_after_slow_;
  Field du_;  // physics increment to the wind
  Field dry_flux_;  // dry_flux_solver
  Field dtheta_;
  Field dtheta_cld_;
  std::unique_ptr<SiStage> stage_;
  int timestep_ = 0;
};

// ---------------------------------------------------------------------------
// TR-BDF2 (tr_bdf2_timestep_alg_mod): a trapezoidal stage over 2 gamma dt to
// state_m, then a BDF2 stage from a blend of the start, transported and TR
// states to the end of the step. Each stage iterates transport (outer) and
// the semi-implicit solve (inner) with its own operators and solvers.
// ---------------------------------------------------------------------------

class TrBdf2Timestep : public TimestepMethod {
 public:
  explicit TrBdf2Timestep(Model& model) {
    const Settings& s = model.settings;
    if (s.si_momentum_equation || !s.use_wavedynamics || s.horizontal_transport_predictor ||
        s.si.guess_np1 || s.limit_cfl || s.transport.cheap_update)
      throw std::runtime_error("gungho_model port: this combination of TR-BDF2 options is not ported");
    if (s.moisture_formulation != "dry")
      throw std::runtime_error("gungho_model port: TR-BDF2 is ported for dry dynamics only");
    if (!s.si.split_w && (model.k_h == 0 && model.k_v == 0)) throw std::runtime_error("gungho_model port: split_w = .false. is ported at higher order only");
    if (static_cast<int>(s.inner_iterations_tr.size()) < s.outer_iterations ||
        static_cast<int>(s.inner_iterations_bdf2.size()) < s.outer_iterations)
      throw std::runtime_error("inner_iterations_tr and inner_iterations_bdf2 need a value for each outer iteration");
    state_[igh_u] = Field(model.u.fs_ptr());
    state_[igh_t] = Field(model.theta.fs_ptr());
    state_[igh_d] = Field(model.rho.fs_ptr());
    state_[igh_p] = Field(model.exner.fs_ptr());
    for (Bundle* b : {&state_n_, &state_m_, &state_dag_, &state_to_adv_, &state_aft_adv_, &state_q_, &state_bdf_,
                      &rhs_n_, &rhs_m_, &rhs_bdf_, &rhs_np1_, &rhs_adv_, &rhs_phys_})
      *b = clone_bundle(state_);
    dtheta_ = Field(model.theta.fs_ptr(), "dtheta");
    du_ = Field(model.u.fs_ptr(), "du");
    builtins::setval_c(dtheta_, 0.0);
    builtins::setval_c(du_, 0.0);
    for (const Field& f : rhs_phys_) builtins::setval_c(f, 0.0);
    tr_ = std::make_unique<SiStage>(model, SiStepper::tr);
    bdf2_ = std::make_unique<SiStage>(model, SiStepper::bdf2);
    log_event("tr_bdf2_timestep: initialised timestepping algorithm");
  }

  void step(Model& model) override {
    const Settings& s = model.settings;
    if (!s.use_wavedynamics) throw std::runtime_error("gungho_model port: TR-BDF2 without wave dynamics is not ported");
    FemConstants& c = *model.constants;
    ++timestep_;
    const r_def dt = s.dt;
    builtins::setval_X(state_[igh_u], model.u);
    builtins::setval_X(state_[igh_t], model.theta);
    builtins::setval_X(state_[igh_d], model.rho);
    builtins::setval_X(state_[igh_p], model.exner);
    for (int i = 0; i < bundle_size; ++i) {
      builtins::setval_X(state_n_[i], state_[i]);
      builtins::setval_X(state_m_[i], state_[i]);
      builtins::setval_X(state_dag_[i], state_[i]);
    }
    if (s.use_physics) {
      slow_physics(model, du_, dtheta_, mr_unused_);
      builtins::inc_X_plus_Y(state_dag_[igh_t], dtheta_);
      builtins::inc_X_plus_Y(state_dag_[igh_u], du_);
    }
    const int reference_reset_freq = static_cast<int>(std::lround(s.si.reference_reset_time / dt));
    if ((timestep_ - 1) % reference_reset_freq == 0) {
      for (SiStage* st : {tr_.get(), bdf2_.get()}) {
        compute_si_operators_common(model, st->levels, state_[igh_t], state_[igh_d], state_[igh_p]);
        compute_helmholtz_operators(model, st->levels);
      }
    }
    const Field no_dry_flux;  // the dry flux is only accumulated with moisture

    // ---- TR stage ----
    rhs_alg(model, rhs_n_, tr_gamma * dt, state_dag_, state_n_, false, true);
    for (int i = 0; i < bundle_size; ++i) builtins::setval_X(state_to_adv_[i], state_dag_[i]);
    if (!s.si_momentum_equation) {  // predictors_alg
      if (s.horizontal_transport_predictor) hori_mass_matrix_solver_alg(model, state_to_adv_[igh_u], rhs_n_[igh_u], &state_to_adv_[igh_u]);
      else mass_matrix_solver_alg(c, s.solver, state_to_adv_[igh_u], rhs_n_[igh_u]);
    }
    if (s.transport.use_density_predictor) density_predictor(model, state_to_adv_[igh_d], state_n_[igh_u], tr_gamma * dt);
    const Operator* mm_vel_tr = s.dlayer_on ? &get_mm_w2_dl(model, tr_->levels[0]) : nullptr;
    for (int outer = 1; outer <= s.outer_iterations; ++outer) {
      const TransportOuterState outer_tr{outer, nullptr, nullptr, nullptr, make_tracer_hook(model, outer, Stepper::tr)};
      gungho_transport_control_alg(model, rhs_adv_, state_to_adv_, state_m_[igh_u], state_n_[igh_u], Stepper::tr, nullptr,
                                   nullptr, &outer_tr);
      if (s.use_physics && s.physics.write_conservation_diag && outer == s.outer_iterations)
        after_transport_diag(model, state_dag_[igh_d], rhs_adv_[igh_d]);
      if (outer == s.outer_iterations) {
        // The state after transport alone (the wind increment to strong form).
        mass_matrix_solver_alg(c, s.solver, du_, rhs_adv_[igh_u]);
        builtins::X_plus_Y(state_aft_adv_[igh_u], du_, state_to_adv_[igh_u]);
        for (const int i : {igh_t, igh_d, igh_p}) builtins::X_plus_Y(state_aft_adv_[i], rhs_adv_[i], state_to_adv_[i]);
      }
      weak_form_theta(c);
      for (int inner = 1; inner <= s.inner_iterations_tr[outer - 1]; ++inner) {
        char line[64];
        std::snprintf(line, sizeof line, "TR loop indices (o, i): %3d%3d", outer, inner);
        log_event(line);
        rhs_alg(model, rhs_m_, -tr_gamma * dt, state_m_, state_m_, true, inner == 1, mm_vel_tr);
        for (int i = 0; i < bundle_size; ++i) builtins::aX_plus_Y(rhs_m_[i], -1.0, rhs_m_[i], rhs_n_[i]);
        for (int i = 0; i < bundle_size; ++i) builtins::X_plus_Y(rhs_m_[i], rhs_m_[i], rhs_adv_[i]);
        if (inner > 1) {
          builtins::setval_c(rhs_m_[igh_d], 0.0);
          builtins::setval_c(rhs_m_[igh_t], 0.0);
        }
        solver_step(model, *tr_, state_m_, rhs_m_, inner == 1, no_dry_flux);
        if (s.exner_from_eos) derive_exner_from_eos(model, state_m_);
      }
    }

    // ---- blend: the first guess at the end of the step, and the BDF2 base ----
    const r_def half_over_gamma = 0.5 / tr_gamma;
    for (int i = 0; i < bundle_size; ++i) {
      builtins::aX_plus_bY(state_[i], 1.0 - half_over_gamma, state_n_[i], half_over_gamma, state_m_[i]);
      builtins::aX_plus_Y(state_q_[i], -1.0, state_to_adv_[i], state_aft_adv_[i]);
      builtins::X_plus_Y(state_q_[i], state_q_[i], state_dag_[i]);
      builtins::aX_plus_bY(state_bdf_[i], 1.0 - tr_gamma3, state_q_[i], tr_gamma3, state_m_[i]);
    }
    // compute_rhs_bdf_from_state_bdf
    builtins::setval_c(rhs_bdf_[igh_u], 0.0);
    ops::matrix_vector(rhs_bdf_[igh_u], state_bdf_[igh_u], c.mass_matrix(FsKind::W2));
    ops::enforce_bc(rhs_bdf_[igh_u]);
    ops::dg_matrix_vector(rhs_bdf_[igh_t], state_bdf_[igh_t], c.mass_matrix(FsKind::Wtheta));
    builtins::setval_X(rhs_bdf_[igh_d], state_bdf_[igh_d]);
    builtins::setval_c(rhs_bdf_[igh_p], 0.0);

    // ---- BDF2 stage ----
    const Operator* mm_vel_bdf2 = s.dlayer_on ? &get_mm_w2_dl(model, bdf2_->levels[0]) : nullptr;
    for (int outer = 1; outer <= s.outer_iterations; ++outer) {
      const TransportOuterState outer_bdf{outer, nullptr, nullptr, nullptr, make_tracer_hook(model, outer, Stepper::bdf2)};
      gungho_transport_control_alg(model, rhs_adv_, state_bdf_, state_[igh_u], state_n_[igh_u], Stepper::bdf2, nullptr,
                                   nullptr, &outer_bdf);
      if (s.use_physics && s.physics.write_conservation_diag && outer == s.outer_iterations)
        after_transport_diag(model, state_bdf_[igh_d], rhs_adv_[igh_d]);
      weak_form_theta(c);
      rhs_alg(model, rhs_np1_, -tr_gamma2 * dt, state_, state_, true, true, mm_vel_bdf2);
      if (s.use_physics) {
        calc_phys_predictors(model, rhs_np1_, rhs_adv_, rhs_bdf_, state_);
        fast_physics(model, du_, dtheta_);
        for (const Field& f : rhs_phys_) builtins::setval_c(f, 0.0);
        dg_inc_matrix_vector(rhs_phys_[igh_t], dtheta_, c.mass_matrix(FsKind::Wtheta));
        ops::matrix_vector(rhs_phys_[igh_u], du_, c.mass_matrix(FsKind::W2));
        ops::enforce_bc(rhs_phys_[igh_u]);
      }
      for (int inner = 1; inner <= s.inner_iterations_bdf2[outer - 1]; ++inner) {
        char line[64];
        std::snprintf(line, sizeof line, "BDF loop indices (o, i): %3d%3d", outer, inner);
        log_event(line);
        if (inner > 1) rhs_alg(model, rhs_np1_, -tr_gamma2 * dt, state_, state_, true, false, mm_vel_bdf2);
        for (int i = 0; i < bundle_size; ++i) builtins::aX_plus_Y(rhs_np1_[i], -1.0, rhs_np1_[i], rhs_bdf_[i]);
        for (int i = 0; i < bundle_size; ++i) builtins::X_plus_Y(rhs_np1_[i], rhs_np1_[i], rhs_adv_[i]);
        for (int i = 0; i < bundle_size; ++i) builtins::X_plus_Y(rhs_np1_[i], rhs_np1_[i], rhs_phys_[i]);
        if (inner > 1) {
          builtins::setval_c(rhs_np1_[igh_d], 0.0);
          builtins::setval_c(rhs_np1_[igh_t], 0.0);
        }
        solver_step(model, *bdf2_, state_, rhs_np1_, inner == 1, no_dry_flux);
        if (s.exner_from_eos) derive_exner_from_eos(model, state_);
      }
    }

    if (s.smagorinsky.on) smagorinsky_mixing(model, state_[igh_t], state_[igh_u], state_[igh_d], dt);  // mixing_alg
    if (s.viscosity) apply_viscosity(model, state_[igh_t], state_[igh_u], s.viscosity_mu, dt);
    builtins::setval_X(model.u, state_[igh_u]);
    builtins::setval_X(model.theta, state_[igh_t]);
    builtins::setval_X(model.rho, state_[igh_d]);
    builtins::setval_X(model.exner, state_[igh_p]);
    if (s.use_physics) map_physics_fields(model);
  }

 private:
  // The theta increment of transport in weak form (mm_wt applied).
  void weak_form_theta(FemConstants& c) {
    builtins::setval_X(dtheta_, rhs_adv_[igh_t]);
    builtins::setval_c(rhs_adv_[igh_t], 0.0);
    dg_inc_matrix_vector(rhs_adv_[igh_t], dtheta_, c.mass_matrix(FsKind::Wtheta));
  }

  Bundle state_, state_n_, state_m_, state_dag_, state_to_adv_, state_aft_adv_, state_q_, state_bdf_;
  Bundle rhs_n_, rhs_m_, rhs_bdf_, rhs_np1_, rhs_adv_, rhs_phys_;
  std::array<Field, nummr> mr_unused_;
  Field du_, dtheta_;
  std::unique_ptr<SiStage> tr_, bdf2_;
  int timestep_ = 0;
};

}  // namespace

std::unique_ptr<TimestepMethod> make_semi_implicit_timestep(Model& model) {
  return std::make_unique<SemiImplicitTimestep>(model);
}

std::unique_ptr<TimestepMethod> make_tr_bdf2_timestep(Model& model) { return std::make_unique<TrBdf2Timestep>(model); }

}  // namespace gungho_model
