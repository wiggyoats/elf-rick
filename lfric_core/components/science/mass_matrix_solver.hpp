// The mass-matrix solve M y = x: ports of sci_mass_matrix_solver_alg_mod and
// the operator and preconditioners it uses. Works in 64 bits.
#pragma once

#include <memory>
#include <stdexcept>
#include <string>

#include "infrastructure/field.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/operator.hpp"
#include "components/science/builtins.hpp"
#include "components/science/fem_constants.hpp"
#include "components/science/operators.hpp"
#include "components/science/solver.hpp"

namespace lfric {

// Port of sci_mass_matrix_operator_alg_mod: y = M x, with boundary conditions.
class MassMatrixOperator : public LinearOperatorT<r_def> {
 public:
  MassMatrixOperator(const Operator& mass_matrix, const bool apply_bc) : mass_matrix_(mass_matrix), apply_bc_(apply_bc) {}
  void apply(const FieldVector& x, const FieldVector& y) override {
    builtins::setval_c(y[0], 0.0);
    ops::matrix_vector(y[0], x[0], mass_matrix_);
    if (apply_bc_) ops::enforce_bc(y[0]);
  }

 private:
  const Operator& mass_matrix_;
  bool apply_bc_;
};

// Port of sci_diagonal_preconditioner_alg_mod: y = x / diagonal.
class DiagonalPreconditioner : public PreconditionerT<r_def> {
 public:
  explicit DiagonalPreconditioner(const Field& diagonal) : diagonal_(diagonal.fs_ptr()) {
    builtins::setval_X(diagonal_, diagonal);
  }
  void apply(const FieldVector& x, const FieldVector& y) override { builtins::X_divideby_Y(y[0], x[0], diagonal_); }

 private:
  Field diagonal_;
};

class NullPreconditionerRdef : public PreconditionerT<r_def> {
 public:
  void apply(const FieldVector& x, const FieldVector& y) override { y.copy(x); }
};

// The &solver namelist.
struct MassMatrixSolverSettings {
  std::string method, preconditioner;  // 'bicgstab' or 'chebyshev'; 'diagonal' or 'none'
  int maximum_iterations = 0;
  r_def tolerance = 0.0;
  bool monitor_convergence = true, fail_on_non_converged = true;
};

// Port of sci_operator_tri_solve_kernel_mod: y = M^-1 x for the lowest-order
// Wtheta mass matrix, tridiagonal in each column. The Fortran's automatic
// arrays (0:nlayers) are fixed-size here, up to max_tri.
struct operator_tri_solve_kernel {
  static constexpr const char* name = "operator_tri_solve";
  static constexpr int max_tri = lfric::max_column_layers;  // largest column (levels + 1)
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),  // y
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1)),   // x
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1),
                               psy::ANY_DISCONTINUOUS_SPACE(1)));  // mass_matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;

  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 5 * lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& y, const psy::in<>& x,
                               const psy::in_operator<>& matrix) const {
    const int nlayers = col.nlayers;
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, tri_p, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, tri_0, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, tri_m, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, x_new, column_levels);
    LFRIC_COLUMN_ARRAY(r_def, tri_p_new, column_levels);
    tri_0[0] = 0.0;
    tri_m[0] = 0.0;
    for (int k = 0; k < nlayers; ++k) {
      tri_0[k] = matrix(k, 0, 0) + tri_0[k];
      tri_p[k] = matrix(k, 0, 1);
      tri_m[k + 1] = matrix(k, 1, 0);
      tri_0[k + 1] = matrix(k, 1, 1);
    }
    tri_p[nlayers] = 0.0;
    r_def denom = 1.0 / tri_0[0];
    tri_p_new[0] = tri_p[0] * denom;
    x_new[0] = x(0, 0) * denom;
    for (int k = 1; k <= nlayers; ++k) {
      denom = 1.0 / (tri_0[k] - tri_m[k] * tri_p_new[k - 1]);
      tri_p_new[k] = tri_p[k] * denom;
      x_new[k] = (x(0, k) - tri_m[k] * x_new[k - 1]) * denom;
    }
    y(0, nlayers) = x_new[nlayers];
    for (int k = nlayers - 1; k >= 0; --k) y(0, k) = x_new[k] - tri_p_new[k] * y(0, k + 1);
  }
};

inline void operator_tri_solve(const Field& y, const Field& x, const Operator& mm) {
  if (y.fs().nlayers() + 1 > operator_tri_solve_kernel::max_tri)
    throw std::runtime_error("operator_tri_solve: too many layers");
  psy::invoke(operator_tri_solve_kernel{}, y, x, mm);
}

// Port of mass_matrix_solver_alg for a W1 or W2 field: solves M y = x
// iteratively, with the boundary conditions on the bottom and top unless
// bc_flag is false. A lowest-order Wtheta field is solved directly.
inline void mass_matrix_solver_alg(FemConstants& c, const MassMatrixSolverSettings& s, const Field& y,
                                   const Field& x, const bool bc_flag = true) {
  const FsKind kind = x.fs().kind();
  if (kind == FsKind::Wtheta && x.fs().element_order_h() == 0 && x.fs().element_order_v() == 0) {
    operator_tri_solve(y, x, c.mass_matrix(FsKind::Wtheta));
    return;
  }
  if (kind != FsKind::W2 && kind != FsKind::W1 && kind != FsKind::Wtheta && kind != FsKind::W2H)
    throw std::runtime_error("mass_matrix_solver_alg: only W1, W2, W2H and Wtheta are ported");
  const bool w1 = kind == FsKind::W1, wt = kind == FsKind::Wtheta, w2h = kind == FsKind::W2H;
  const r_def solver_a_tol = 1.0e-16;
  const Operator& mass_matrix = c.mass_matrix(kind);
  const Field& diagonal = w1 ? c.mass_matrix_diagonal_w1() : wt ? c.mass_matrix_diagonal_wtheta() : w2h ? c.mass_matrix_diagonal_w2h() : c.mass_matrix_diagonal_w2();
  // name_from_functionspace, padded as LFRic's string is.
  log_event(std::string("Mass matrix solve for ") + (w1 ? "W1    " : wt ? "Wtheta" : w2h ? "W2h   " : "W2    ") + "           space.",
            LogLevel::Debug);
  // Wtheta takes no boundary condition (apply_bc is set for W1, W2, W2v).
  MassMatrixOperator op(mass_matrix, (wt || w2h) ? false : bc_flag);
  log_event("Created mass matrix operator", LogLevel::Debug);
  std::unique_ptr<PreconditionerT<r_def>> prec;
  if (s.preconditioner == "diagonal") {
    prec = std::make_unique<DiagonalPreconditioner>(diagonal);
    log_event("Created diagonal pre-conditioner", LogLevel::Debug);
  } else if (s.preconditioner == "none") {
    prec = std::make_unique<NullPreconditionerRdef>();
  } else {
    throw std::runtime_error("mass-matrix preconditioner '" + s.preconditioner + "' is not ported");
  }
  std::unique_ptr<IterativeSolverT<r_def>> solver;
  if (s.method == "cg") {
    solver = std::make_unique<ConjugateGradientT<r_def>>(op, *prec, s.tolerance, solver_a_tol, s.maximum_iterations,
                                                         s.monitor_convergence, s.fail_on_non_converged);
  } else if (s.method == "bicgstab") {
    solver = std::make_unique<BiCGStabT<r_def>>(op, *prec, s.tolerance, solver_a_tol, s.maximum_iterations,
                                                s.monitor_convergence, s.fail_on_non_converged);
  } else if (s.method == "chebyshev") {
    // Bounds on the eigenvalues of the diagonally preconditioned mass
    // matrix (fs_eigenvalues_mod).
    const r_def lmin = w1 ? 0.249 : wt ? 0.499 : 0.498, lmax = w1 ? 3.226 : wt ? 1.501 : 2.151;
    solver = std::make_unique<ChebyshevT<r_def>>(op, *prec, s.tolerance, solver_a_tol, s.maximum_iterations,
                                                 s.monitor_convergence, s.fail_on_non_converged, lmin, lmax);
  } else {
    throw std::runtime_error("mass-matrix solver '" + s.method + "' is not ported");
  }

  builtins::setval_c(y, 0.0);
  const FieldVector vec_x({Field(x.fs_ptr())}), vec_y({Field(y.fs_ptr())});
  builtins::setval_X(vec_x[0], x);
  builtins::setval_X(vec_y[0], y);
  log_event("Gungho: mass matrix solve:", LogLevel::Debug);
  solver->apply(vec_y, vec_x);
  builtins::setval_X(y, vec_y[0]);
}

}  // namespace lfric
