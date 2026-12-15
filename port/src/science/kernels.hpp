// Science kernels: ports of the LFRic "components/science" kernels that
// simple_diffusion uses. Each is a functor with LFRic kernel metadata and a
// column-level operator(), run by psy::invoke (infrastructure/invoke.hpp; a
// kernel needs only infrastructure/kernel.hpp).
//
// Dofmaps are indexed (cell, df) and hold the zero-based index of the
// bottom-layer value; layer k of that dof is at map(cell, df) + k.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "infrastructure/reference_element.hpp"
#include "science/coordinates.hpp"

namespace lfric::kernels {

using Data = lfric::View<r_def*>;
using ConstData = lfric::View<const r_def*>;
using Dofmap = lfric::View<const int**>;
using Basis = lfric::View<const r_def***>;  // (component, df, evaluation point)

inline constexpr int max_ndf_chi = 36;  // coordinate spaces up to order 2 (Wtheta with xyz: 3 x 3 x 4)

// Port of matrix_invert_3x3.
LFRIC_KERNEL void matrix_invert_3x3(const r_def A[3][3], r_def A_inv[3][3]) {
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

// Port of calc_dA_at_w2_kernel (lowest-order W2): the area of each cell face,
// stored at the W2 dof on that face. The transform stands in for the
// kernel's geometry, topology, coord_system and scaled_radius scalars.
struct calc_dA_at_w2_kernel {
  static constexpr const char* name = "calc_dA_at_w2";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  // The Fortran also takes the scalars geometry, topology, coord_system and scaled_radius; here `transform` stands in.
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),                                   // dA
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),              // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));         // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& dA, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    using namespace lfric::ref;
    const int ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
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
      dA(W, k) = dj[W] * psy::sqrt(jtj[W][0]);
      dA(E, k) = dj[E] * psy::sqrt(jtj[E][0]);
      dA(N, k) = dj[N] * psy::sqrt(jtj[N][1]);
      dA(S, k) = dj[S] * psy::sqrt(jtj[S][1]);
      dA(T, k) = dj[T] * psy::sqrt(jtj[T][2]);
      dA(B, k) = dj[B] * psy::sqrt(jtj[B][2]);
    }
  }
};

// Port of calc_detj_at_w2_kernel: adds the Jacobian determinant at each W2
// node to the field.
struct calc_detj_at_w2_kernel {
  static constexpr const char* name = "calc_detj_at_w2";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  // The Fortran also takes the scalars geometry, topology, coord_system and scaled_radius; here `transform` stands in.
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),                                   // detj_w2
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),              // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));         // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& detj_w2, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    const int ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < detj_w2.ndf(); ++df) {
        r_def jac[3][3], detj;
        coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                              diff_basis_chi, df, jac, detj);
        detj_w2(df, k) = detj + detj_w2(df, k);
      }
    }
  }
};

// Port of multiplicity_kernel: counts how many cells share each dof. Real is the field's precision (r_def, or
// r_solver in the solver).
template <class Real>
struct multiplicity_kernel_t {
  static constexpr const char* name = "multiplicity";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)));
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& field) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < field.ndf(); ++df) field(df, k) = field(df, k) + Real(1);
  }
};
using multiplicity_kernel = multiplicity_kernel_t<r_def>;

// The same kernels called directly on one column, for algorithms not yet
// written with psy::invoke.
LFRIC_KERNEL void calc_detj_at_w2_code(const int cell, const int nlayers, const Data& detj_w2,
                                                 const ConstData& chi1, const ConstData& chi2, const ConstData& chi3,
                                                 const ConstData& panel_id, const coords::ChiTransform& transform,
                                                 const int /*ndf_w2*/, const Dofmap& map_w2, const int /*ndf_chi*/,
                                                 const Dofmap& map_chi, const Basis& basis_chi,
                                                 const Basis& diff_basis_chi, const Dofmap& map_pid) {
  psy::in_vector<3> chi{{}, map_chi, cell};
  chi.data[0] = chi1;
  chi.data[1] = chi2;
  chi.data[2] = chi3;
  calc_detj_at_w2_kernel{transform}(psy::Column{cell, nlayers}, psy::out<>{detj_w2, map_w2, cell}, chi,
                                    psy::in<>{panel_id, map_pid, cell}, basis_chi, diff_basis_chi);
}

LFRIC_KERNEL void multiplicity_code(const int cell, const int nlayers, const Data& field, const int /*ndf*/,
                                              const Dofmap& map) {
  multiplicity_kernel{}(psy::Column{cell, nlayers}, psy::out<>{field, map, cell});
}

}  // namespace lfric::kernels
