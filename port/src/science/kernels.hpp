// Science kernels: ports of the LFRic "components/science" kernels that
// simple_diffusion uses. Each works on one column of cells and is callable
// from inside a Kokkos parallel loop.
//
// Dofmaps are indexed (cell, df) and hold the zero-based index of the
// bottom-layer value; layer k of that dof is at map(cell, df) + k.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/reference_element.hpp"
#include "science/coordinates.hpp"

namespace lfric::kernels {

using Data = Kokkos::View<r_def*>;
using ConstData = Kokkos::View<const r_def*>;
using Dofmap = Kokkos::View<const int**>;
using Basis = Kokkos::View<const r_def***>;  // (component, df, evaluation point)

inline constexpr int max_ndf_chi = 36;  // coordinate spaces up to order 2 (Wtheta with xyz: 3 x 3 x 4)

// Port of matrix_invert_3x3.
KOKKOS_INLINE_FUNCTION void matrix_invert_3x3(const r_def A[3][3], r_def A_inv[3][3]) {
  r_def det_inv = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
                   A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
                   A[0][2] * (A[1][0] * A[2][1] - A[2][0] * A[1][1]));
  det_inv = 1.0 / det_inv;
  A_inv[0][0] = (A[1][1] * A[2][2] - A[1][2] * A[2][1]) * det_inv;
  A_inv[0][1] = -(A[0][1] * A[2][2] - A[0][2] * A[2][1]) * det_inv;
  A_inv[0][2] = (A[0][1] * A[1][2] - A[0][2] * A[1][1]) * det_inv;
  A_inv[1][0] = -(A[1][0] * A[2][2] - A[1][2] * A[2][0]) * det_inv;
  A_inv[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[2][0]) * det_inv;
  A_inv[1][2] = -(A[0][0] * A[1][2] - A[0][2] * A[1][0]) * det_inv;
  A_inv[2][0] = (A[1][0] * A[2][1] - A[1][1] * A[2][0]) * det_inv;
  A_inv[2][1] = -(A[0][0] * A[2][1] - A[0][1] * A[2][0]) * det_inv;
  A_inv[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) * det_inv;
}

// Port of calc_dA_at_w2_code (lowest-order W2): the area of each cell face,
// stored at the W2 dof on that face.
KOKKOS_INLINE_FUNCTION void calc_dA_at_w2_code(const int cell, const int nlayers, const Data& dA,
                                               const ConstData& chi1, const ConstData& chi2, const ConstData& chi3,
                                               const ConstData& panel_id, const coords::ChiTransform& transform,
                                               const Dofmap& map_w2, const int ndf_chi, const Dofmap& map_chi,
                                               const Basis& basis_chi, const Basis& diff_basis_chi,
                                               const Dofmap& map_pid) {
  using namespace lfric::ref;
  const int ipanel = static_cast<int>(panel_id(map_pid(cell, 0)));
  r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
  for (int k = 0; k < nlayers; ++k) {
    for (int df = 0; df < ndf_chi; ++df) {
      chi1_e[df] = chi1(map_chi(cell, df) + k);
      chi2_e[df] = chi2(map_chi(cell, df) + k);
      chi3_e[df] = chi3(map_chi(cell, df) + k);
    }
    r_def dj[n_faces];
    r_def jtj[n_faces][3];  // diagonal of J^-1 J^-T at each W2 node
    for (int df = 0; df < n_faces; ++df) {
      r_def jac[3][3], jac_inv[3][3];
      coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                            diff_basis_chi, df, jac, dj[df]);
      matrix_invert_3x3(jac, jac_inv);
      for (int a = 0; a < 3; ++a) {
        r_def s = 0.0;
        for (int c = 0; c < 3; ++c) s = coords::matmul_step(s, jac_inv[a][c], jac_inv[a][c]);
        jtj[df][a] = s;
      }
    }
    dA(map_w2(cell, W) + k) = dj[W] * Kokkos::sqrt(jtj[W][0]);
    dA(map_w2(cell, E) + k) = dj[E] * Kokkos::sqrt(jtj[E][0]);
    dA(map_w2(cell, N) + k) = dj[N] * Kokkos::sqrt(jtj[N][1]);
    dA(map_w2(cell, S) + k) = dj[S] * Kokkos::sqrt(jtj[S][1]);
    dA(map_w2(cell, T) + k) = dj[T] * Kokkos::sqrt(jtj[T][2]);
    dA(map_w2(cell, B) + k) = dj[B] * Kokkos::sqrt(jtj[B][2]);
  }
}

// Port of calc_detj_at_w2_code: adds the Jacobian determinant at each W2 node
// to the field.
KOKKOS_INLINE_FUNCTION void calc_detj_at_w2_code(const int cell, const int nlayers, const Data& detj_w2,
                                                 const ConstData& chi1, const ConstData& chi2, const ConstData& chi3,
                                                 const ConstData& panel_id, const coords::ChiTransform& transform,
                                                 const int ndf_w2, const Dofmap& map_w2, const int ndf_chi,
                                                 const Dofmap& map_chi, const Basis& basis_chi,
                                                 const Basis& diff_basis_chi, const Dofmap& map_pid) {
  const int ipanel = static_cast<int>(panel_id(map_pid(cell, 0)));
  r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
  for (int k = 0; k < nlayers; ++k) {
    for (int df = 0; df < ndf_chi; ++df) {
      chi1_e[df] = chi1(map_chi(cell, df) + k);
      chi2_e[df] = chi2(map_chi(cell, df) + k);
      chi3_e[df] = chi3(map_chi(cell, df) + k);
    }
    for (int df = 0; df < ndf_w2; ++df) {
      r_def jac[3][3], detj;
      coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                            diff_basis_chi, df, jac, detj);
      detj_w2(map_w2(cell, df) + k) = detj + detj_w2(map_w2(cell, df) + k);
    }
  }
}

// Port of multiplicity_code: counts how many cells share each dof.
KOKKOS_INLINE_FUNCTION void multiplicity_code(const int cell, const int nlayers, const Data& field, const int ndf,
                                              const Dofmap& map) {
  for (int k = 0; k < nlayers; ++k)
    for (int df = 0; df < ndf; ++df) field(map(cell, df) + k) = field(map(cell, df) + k) + 1.0;
}

}  // namespace lfric::kernels
