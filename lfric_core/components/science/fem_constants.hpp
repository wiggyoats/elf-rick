// Operators and fields that depend only on the mesh, built on first use and
// kept: ports of the lowest-order ("fv") parts of LFRic's sci_fem_constants_mod
// and gungho's solver_constants_mod.
#pragma once

#include <memory>

#include "components/driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/operator.hpp"
#include "components/science/fem_kernels.hpp"

namespace lfric {

// Operators that depend only on the mesh, built on first use and shared.
// Port of the lowest-order ("fv") parts of sci_fem_constants_mod.
class FemConstants {
 public:
  // `meshes` and `coordinates` must outlive this object.
  // element_order_h, element_order_v: the "fe" constants at order > 0 (their
  // quadrature has order + 3 points each way), the "fv" ones at order 0.
  FemConstants(const Meshes& meshes, const Coordinates& coordinates,
               FunctionSpaceCollection& spaces, int element_order_h = 0, int element_order_v = 0);

  const Operator& mass_matrix(FsKind space);  // W1, W2, W2V, W2H, W3 or Wtheta
  const Field& mass_matrix_diagonal_w1();
  const Field& mass_matrix_diagonal_wtheta();
  const Field& inverse_lumped_mass_matrix_w1();  // get_inverse_lumped_mass_matrix_fv(W1)
  const Operator& curl();  // W1 -> W2
  const Operator& inverse_mass_matrix_w3();
  const Field& mass_matrix_diagonal_w2();
  const Field& mass_matrix_diagonal_w2h();
  const Operator& div();  // W2 -> W3
  const Operator& im3_div();  // inverse W3 mass matrix times div (get_im3_div_fv)
  // Solver-precision versions (port of gungho's solver_constants_mod).
  const SolverOperator& inverse_mass_matrix_w3_r_solver();
  const SolverOperator& im3_div_r_solver();  // inverse W3 mass matrix times div
  const kernels::QuadratureViews& quadrature() const { return qr_; }

  std::shared_ptr<const FunctionSpace> fs(FsKind space) {
    return spaces_.get_fs(meshes_.prime, k_h_, k_v_, space);
  }
  const Coordinates& coordinates() const { return coordinates_; }

 private:
  const Meshes& meshes_;
  const Coordinates& coordinates_;
  FunctionSpaceCollection& spaces_;
  int k_h_ = 0, k_v_ = 0;
  kernels::QuadratureViews qr_;  // (order + 3)^2 x (order + 3) Gaussian
  Operator mm_w1_, curl_;
  Field mm_w1_diag_, mm_w1_lumped_inv_, mm_wtheta_diag_;
  Operator mm_w2_, mm_w2v_, mm_w2h_, mm_w3_, mm_wtheta_, mm_w3_inv_, div_, im3_div_;
  SolverOperator mm_w3_inv_r_solver_, im3_div_r_solver_;
  Field mm_w2_diag_, mm_w2h_diag_;
};

}  // namespace lfric
