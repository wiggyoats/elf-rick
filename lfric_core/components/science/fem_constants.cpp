#include "components/science/fem_constants.hpp"

#include <stdexcept>

#include "infrastructure/quadrature.hpp"
#include "components/science/builtins.hpp"
#include "components/science/operators.hpp"

namespace lfric {

FemConstants::FemConstants(const Meshes& meshes, const Coordinates& coordinates, FunctionSpaceCollection& spaces,
                           const int element_order_h, const int element_order_v)
    : meshes_(meshes),
      coordinates_(coordinates),
      spaces_(spaces),
      k_h_(element_order_h),
      k_v_(element_order_v),
      qr_(QuadratureXYoZ(element_order_h + 3, element_order_h + 3, element_order_v + 3)) {}

const Operator& FemConstants::mass_matrix(const FsKind space) {
  Operator& mm = space == FsKind::W1    ? mm_w1_
                 : space == FsKind::W2  ? mm_w2_
                 : space == FsKind::W2V ? mm_w2v_
                 : space == FsKind::W2H ? mm_w2h_
                 : space == FsKind::W3  ? mm_w3_
                                        : mm_wtheta_;
  if (space != FsKind::W1 && space != FsKind::W2 && space != FsKind::W2V && space != FsKind::W2H && space != FsKind::W3 && space != FsKind::Wtheta)
    throw std::runtime_error("FemConstants: no mass matrix for this space");
  if (!mm.is_initialised()) {
    mm = Operator(fs(space), fs(space), "mass_matrix");
    if (space == FsKind::W1)
      ops::compute_mass_matrix_w1(mm, coordinates_, qr_);
    else if (space == FsKind::W2 || space == FsKind::W2V || space == FsKind::W2H) {
      ops::compute_mass_matrix_w2(mm, coordinates_, qr_);
      // Lump the W2 mass matrix along the edge of a non-periodic domain (get_mass_matrix_fv/_fe).
      if (space != FsKind::W2V && !mm.fs_from().mesh().is_topology_periodic()) {
        const Field dummy_field(fs(space), "dummy_field");
        builtins::setval_c(dummy_field, 0.0);
        psy::invoke(kernels::edge_lump_w2_mass_matrix_kernel{}, mm, psy::stencil(dummy_field, 1));
      }
    }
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

const Field& FemConstants::mass_matrix_diagonal_w2h() {
  if (!mm_w2h_diag_.is_initialised()) {
    const Operator& mm = mass_matrix(FsKind::W2H);
    mm_w2h_diag_ = Field(fs(FsKind::W2H), "mm_w2h_diag");
    builtins::setval_c(mm_w2h_diag_, 0.0);
    ops::mm_diagonal(mm_w2h_diag_, mm);
  }
  return mm_w2h_diag_;
}

const Field& FemConstants::mass_matrix_diagonal_w1() {
  if (!mm_w1_diag_.is_initialised()) {
    const Operator& mm = mass_matrix(FsKind::W1);
    mm_w1_diag_ = Field(fs(FsKind::W1), "mm_w1_diag");
    builtins::setval_c(mm_w1_diag_, 0.0);
    ops::mm_diagonal(mm_w1_diag_, mm);
  }
  return mm_w1_diag_;
}

const Field& FemConstants::mass_matrix_diagonal_wtheta() {
  if (!mm_wtheta_diag_.is_initialised()) {
    const Operator& mm = mass_matrix(FsKind::Wtheta);
    mm_wtheta_diag_ = Field(fs(FsKind::Wtheta), "mm_wtheta_diag");
    builtins::setval_c(mm_wtheta_diag_, 0.0);
    ops::mm_diagonal(mm_wtheta_diag_, mm);
  }
  return mm_wtheta_diag_;
}

// The W1 mass matrix applied to ones, inverted point by point.
const Field& FemConstants::inverse_lumped_mass_matrix_w1() {
  if (!mm_w1_lumped_inv_.is_initialised()) {
    const Operator& mm = mass_matrix(FsKind::W1);
    const Field ones(fs(FsKind::W1));
    mm_w1_lumped_inv_ = Field(fs(FsKind::W1), "mm_w1_diag_fv");
    builtins::setval_c(ones, 1.0);
    builtins::setval_c(mm_w1_lumped_inv_, 0.0);
    ops::matrix_vector(mm_w1_lumped_inv_, ones, mm);
    builtins::inc_X_powint_n(mm_w1_lumped_inv_, -1);
  }
  return mm_w1_lumped_inv_;
}

const Operator& FemConstants::curl() {
  if (!curl_.is_initialised()) {
    curl_ = Operator(fs(FsKind::W2), fs(FsKind::W1), "curl");
    ops::compute_curl_operator(curl_, coordinates_, qr_);
  }
  return curl_;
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
