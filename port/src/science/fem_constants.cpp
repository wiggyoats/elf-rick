#include "science/fem_constants.hpp"

#include <stdexcept>

#include "infrastructure/quadrature.hpp"
#include "science/builtins.hpp"
#include "science/operators.hpp"

namespace lfric {

FemConstants::FemConstants(const Meshes& meshes, const Coordinates& coordinates, FunctionSpaceCollection& spaces)
    : meshes_(meshes), coordinates_(coordinates), spaces_(spaces), qr_(QuadratureXYoZ(3, 3, 3)) {}

const Operator& FemConstants::mass_matrix(const FsKind space) {
  Operator& mm = space == FsKind::W2    ? mm_w2_
                 : space == FsKind::W2V ? mm_w2v_
                 : space == FsKind::W3  ? mm_w3_
                                        : mm_wtheta_;
  if (space != FsKind::W2 && space != FsKind::W2V && space != FsKind::W3 && space != FsKind::Wtheta)
    throw std::runtime_error("FemConstants: no mass matrix for this space");
  if (!mm.is_initialised()) {
    mm = Operator(fs(space), fs(space), "mass_matrix");
    if (space == FsKind::W2 || space == FsKind::W2V)
      ops::compute_mass_matrix_w2(mm, coordinates_, qr_);
    else
      ops::compute_mass_matrix_w_scalar(mm, coordinates_, qr_);
  }
  return mm;
}

const Operator& FemConstants::inverse_mass_matrix_w3() {
  if (!mm_w3_inv_.is_initialised()) {
    const Operator& mm = mass_matrix(FsKind::W3);
    mm_w3_inv_ = Operator(fs(FsKind::W3), fs(FsKind::W3), "mm_w3_inv");
    ops::invert_local_operator(mm_w3_inv_, mm);
  }
  return mm_w3_inv_;
}

const Field& FemConstants::mass_matrix_diagonal_w2() {
  if (!mm_w2_diag_.is_initialised()) {
    const Operator& mm = mass_matrix(FsKind::W2);
    mm_w2_diag_ = Field(fs(FsKind::W2), "mm_w2_diag");
    builtins::setval_c(mm_w2_diag_, 0.0);
    ops::mm_diagonal(mm_w2_diag_, mm);
  }
  return mm_w2_diag_;
}

const Operator& FemConstants::div() {
  if (!div_.is_initialised()) {
    div_ = Operator(fs(FsKind::W3), fs(FsKind::W2), "div");
    ops::compute_div_operator(div_, coordinates_, qr_);
  }
  return div_;
}

const Operator& FemConstants::im3_div() {
  if (!im3_div_.is_initialised()) {
    const Operator& m3_inv = inverse_mass_matrix_w3();
    const Operator& d = div();
    im3_div_ = Operator(fs(FsKind::W3), fs(FsKind::W2), "im3_div");
    ops::operator_x_times_y(im3_div_, m3_inv, d);
  }
  return im3_div_;
}

const SolverOperator& FemConstants::inverse_mass_matrix_w3_r_solver() {
  if (!mm_w3_inv_r_solver_.is_initialised())
    mm_w3_inv_r_solver_ = inverse_mass_matrix_w3().copy_as<r_solver>("mm_w3_inv_r_solver");
  return mm_w3_inv_r_solver_;
}

const SolverOperator& FemConstants::im3_div_r_solver() {
  if (!im3_div_r_solver_.is_initialised()) {
    const SolverOperator& m3_inv = inverse_mass_matrix_w3_r_solver();
    const SolverOperator div_r_solver = div().copy_as<r_solver>("div_r_solver");
    im3_div_r_solver_ = SolverOperator(fs(FsKind::W3), fs(FsKind::W2), "im3_div_r_solver");
    ops::operator_x_times_y(im3_div_r_solver_, m3_inv, div_r_solver);
  }
  return im3_div_r_solver_;
}

}  // namespace lfric
