// The mass-matrix solve M y = x: ports of sci_mass_matrix_solver_alg_mod and
// the operator and preconditioners it uses. Works in 64 bits.
#pragma once

#include <memory>
#include <stdexcept>
#include <string>

#include "infrastructure/field.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/operator.hpp"
#include "science/builtins.hpp"
#include "science/fem_constants.hpp"
#include "science/operators.hpp"
#include "science/solver.hpp"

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

// Port of mass_matrix_solver_alg for a W2 field: solves M y = x iteratively,
// with the boundary condition of no flow through the bottom and top.
inline void mass_matrix_solver_alg(FemConstants& c, const MassMatrixSolverSettings& s, const Field& y,
                                   const Field& x) {
  if (x.fs().kind() != FsKind::W2) throw std::runtime_error("mass_matrix_solver_alg: only W2 is ported");
  const r_def solver_a_tol = 1.0e-16;
  const Operator& mass_matrix = c.mass_matrix(FsKind::W2);
  const Field& diagonal = c.mass_matrix_diagonal_w2();
  log_event("Mass matrix solve for W2 space.", LogLevel::Debug);
  MassMatrixOperator op(mass_matrix, true);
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
  if (s.method == "bicgstab") {
    solver = std::make_unique<BiCGStabT<r_def>>(op, *prec, s.tolerance, solver_a_tol, s.maximum_iterations,
                                                s.monitor_convergence, s.fail_on_non_converged);
  } else if (s.method == "chebyshev") {
    // Bounds on the eigenvalues of the diagonally preconditioned W2 mass
    // matrix (fs_eigenvalues_mod).
    const r_def w2_lmin = 0.498, w2_lmax = 2.151;
    solver = std::make_unique<ChebyshevT<r_def>>(op, *prec, s.tolerance, solver_a_tol, s.maximum_iterations,
                                                 s.monitor_convergence, s.fail_on_non_converged, w2_lmin, w2_lmax);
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
