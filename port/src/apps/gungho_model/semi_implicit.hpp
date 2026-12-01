// Shared between the two files of the semi-implicit time step:
// si_operators.cpp builds the linearised operators, semi_implicit.cpp solves
// with them and steps the model.
#pragma once

#include <array>
#include <vector>

#include "apps/gungho_model/gungho_model.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/psy.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"
#include "science/fem_kernels.hpp"
#include "science/intergrid.hpp"

namespace gungho_model {

// Positions in the nine-value pressure (Helmholtz) operator, in the order
// LFRic stores them: the cell itself, its N E S W neighbours, one and two
// cells up, one and two cells down.
enum { helm_c_i = 0, helm_n_i, helm_e_i, helm_s_i, helm_w_i, helm_u_i, helm_uu_i, helm_d_i, helm_dd_i, helm_size };
// Positions in the tridiagonal preconditioner: diagonal, above, below.
enum { tri_k = 0, tri_kp1 = 1, tri_km1 = 2 };

// Port of the module data of si_operators_alg_mod, one mesh level.
// The time stepper an operator set is for (dycore_constants_mod).
enum class SiStepper { siqn, tr, bdf2 };
// TR-BDF2 weights: gamma = 1 - sqrt(2)/2, and the BDF2 and blending weights.
inline constexpr lfric::r_def tr_gamma = 0.2928932188134524;
inline constexpr lfric::r_def tr_gamma2 = 0.5 * (1.0 - 2.0 * tr_gamma) / (1.0 - tr_gamma);
inline constexpr lfric::r_def tr_gamma3 = 0.5 * (1.0 - tr_gamma) / tr_gamma;

struct SiOperators {
  int level = 0;  // multigrid level: 0 is the prime mesh
  SiStepper stepper = SiStepper::siqn;
  // Linearised about the reference state (all in solver precision):
  lfric::SolverOperator m3_rho_star;    // W3 -> W3: d(equation of state)/d(density)
  lfric::SolverOperator m3_exner_star;  // W3 -> W3: d(equation of state)/d(Exner pressure)
  lfric::SolverOperator p3theta;        // Wtheta -> W3: d(equation of state)/d(theta)
  lfric::SolverOperator div_star;       // W3 -> W2: the pressure gradient (transpose of a weighted divergence)
  lfric::SolverOperator p2theta;        // Wtheta -> W2: buoyancy
  lfric::SolverOperator ptheta2;        // W2 -> Wtheta: advection of reference theta
  lfric::SolverOperator ptheta2v;       // as ptheta2, in the form the pressure operator uses
  lfric::SolverOperator compound_div;   // W2 -> W3: divergence of (reference density x wind)
  lfric::SolverField rho_at_u;          // reference density at W2 nodes
  std::array<lfric::SolverField, 3> tri_precon;
  std::array<lfric::SolverField, helm_size> helmholtz;
  lfric::SolverField helm_diag;      // one over the pressure operator's diagonal
  lfric::SolverField hb_lumped_inv;  // inverse of the lumped wind operator
  lfric::r_solver tau_u_dt_cp = 0, tau_t_dt = 0, tau_r_dt = 0;
  lfric::r_solver tau_tu_dt2_cp = 0;  // tau_t tau_u dt^2 cp
  // eliminate_variables = 'analytic': theta eliminated from the continuous equations.
  lfric::SolverOperator eliminated_q22;        // W2 -> W2: the buoyancy term in the wind equation
  lfric::SolverOperator eliminated_q32_theta;  // W2 -> W3: the equation of state's dependence on the wind via theta
  lfric::SolverOperator eliminated_q2t;        // Wtheta -> W2 (prime level only): theta in the wind equation
  lfric::Field height_w3, height_wt;           // heights of this level's nodes (get_height_fv)

  // Constants that do not depend on the reference state.
  lfric::Field u_normalisation_rdef;   // W2: one over each basis function's physical size
  lfric::SolverField u_normalisation;  // the same in solver precision
  lfric::SolverField t_normalisation;  // Wtheta: inverse lumped mass matrix
  lfric::Operator mm_w2_dl;            // W2 mass matrix with the damping layer (or the plain one)
  lfric::Operator mm_w2_dl_lagged;     // that without horizontal-vertical coupling
  lfric::SolverOperator mm_w2_si;      // that plus the implicit Coriolis term
};

// Each function handles every multigrid level (one unless l_multigrid).
void create_si_operators(Model& model, std::vector<SiOperators>& levels, SiStepper stepper = SiStepper::siqn);
void compute_si_operators_common(Model& model, std::vector<SiOperators>& levels, const lfric::Field& theta_ref,
                                 const lfric::Field& rho_ref, const lfric::Field& exner_ref);
void compute_helmholtz_operators(Model& model, std::vector<SiOperators>& levels);
const lfric::Field& get_w2_normalisation(Model& model, SiOperators& o);
const lfric::SolverField& get_wtheta_normalisation_r_solver(Model& model, SiOperators& o);
const lfric::SolverOperator& get_mm_w2_si_r_solver(Model& model, SiOperators& o);
// get_w2_mass_matrix(w2_damping_layer_matrix): the W2 mass matrix with the
// damping layer applied to the vertical wind (the plain one without it).
const lfric::Operator& get_mm_w2_dl(Model& model, SiOperators& o);

// One over the row sums of the Wtheta mass matrix (transport.cpp).
const lfric::Field& get_mm_wtheta_lumped_inv(Model& model);

// Port of dg_inc_matrix_vector_kernel: lhs += op x, for an lhs with no dofs
// shared between columns.
template <class Real>
void dg_inc_matrix_vector(const lfric::FieldT<Real>& lhs, const lfric::FieldT<Real>& x,
                          const lfric::OperatorT<Real>& op) {
  const auto l = lhs.data();
  const Kokkos::View<const Real*> xd = x.data();
  const Kokkos::View<const Real***> m = op.matrix();
  const lfric::kernels::Dofmap map1 = lhs.fs().dofmap(), map2 = x.fs().dofmap();
  const int nlayers = lhs.fs().nlayers(), ndf1 = lhs.fs().ndf(), ndf2 = x.fs().ndf();
  lfric::psy::for_each_cell(
      "dg_inc_matrix_vector", lhs.fs().mesh().last_edge_cell(), KOKKOS_LAMBDA(const int cell) {
        lfric::kernels::matrix_vector_code(cell, nlayers, l, xd, m, ndf1, map1, ndf2, map2);
      });
  lhs.set_dirty();
}

// Debugging aid (LFRIC_TRACE): the fingerprint of a solver-precision field,
// converted to 64 bits first, as the instrumented Fortran does it.
inline void trace_solver_field(const std::string& name, const lfric::SolverField& f) {
  if (!lfric::trace_enabled()) return;
  const lfric::Field copy(f.fs_ptr());
  lfric::builtins::real_to_real_X(copy, f);
  lfric::trace(name, copy);
}

}  // namespace gungho_model
