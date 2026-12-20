// Kernels of the finite-element options of the SKEB scheme (skeb_main_alg_mod.x90, skeb_ndisp_alg_mod.x90): the
// weak and strong forms of the curl, the divergence of the horizontal wind and the projection of a W3 field onto
// W1V, each a functor carrying the Fortran kernel's metadata, run by psy::invoke. Ports of the kernels named in each
// comment (the finite-difference options use the kernels in physics/stph instead).
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "components/science/coordinates.hpp"
#include "science/gungho/dynamics_kernels.hpp"
#include "components/science/fem_kernels.hpp"
#include "components/science/kernels.hpp"

namespace gungho_model::skeb_kernels {

using lfric::r_def;
namespace psy = lfric::psy;

// strong_curl_kernel: xi = curl(u) with u in W1, xi in W2, sampled at the nodes of W2 (an evaluator).
// (lfric_core mesh_tools kernel/fem/strong_curl_kernel_mod.f90)
struct strong_curl_kernel {
  static constexpr const char* name = "strong_curl";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),    // xi
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::W1));  // u
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::W1, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& xi, const psy::in<>& u,
                               const psy::Basis& basis_w2, const psy::Basis& diff_basis_w1) const {
    const int ndf2 = xi.ndf(), ndf1 = u.ndf();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df2 = 0; df2 < ndf2; ++df2) {
        r_def curl_u[3] = {0.0, 0.0, 0.0};
        for (int df1 = 0; df1 < ndf1; ++df1)
          for (int i = 0; i < 3; ++i) curl_u[i] = curl_u[i] + u(df1, k) * diff_basis_w1(i, df1, df2);
        // dot_product(basis_w2(:,df2,df2), curl_u)
        r_def s = 0.0;
        for (int i = 0; i < 3; ++i) s = s + basis_w2(i, df2, df2) * curl_u[i];
        xi(df2, k) = s;
      }
  }
};

// set_w1h_dofs_kernel: the eight horizontal dofs of every W1 cell (the first four and the ninth to twelfth) set to a
// value, which leaves a field of W1V. (lfric_core sci_set_w1h_dofs_kernel_mod.F90)
struct set_w1h_dofs_kernel {
  static constexpr const char* name = "set_w1h_dofs";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W1), psy::scalar(psy::GH_REAL, psy::GH_READ));
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field, const r_def value) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < 4; ++df) {
        field(df, k) = value;
        field(df + 8, k) = value;
      }
  }
};

// dot_product_of_components_kernel: the Fortran passes (v, v) to DOT_PRODUCT, so the result is the sum of the squares
// of the three components. (lfric_core sci_dot_product_of_components_kernel_mod.F90)
struct dot_product_of_components_kernel {
  static constexpr const char* name = "dot_product_of_components";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),                 // dot_prod
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1)));       // field1, 2, 3
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& dot_prod, const psy::in_vector<3>& f) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < dot_prod.ndf(); ++df) {
        const r_def v[3] = {f(0, df, k), f(1, df, k), f(2, df, k)};
        // gfortran's DOT_PRODUCT of two length-3 vectors: an in-order sum
        r_def s = 0.0;
        for (int i = 0; i < 3; ++i) s = s + v[i] * v[i];
        dot_prod(df, k) = s;
      }
  }
};

// dg_convert_hdiv_field_kernel: the Cartesian components, at the nodes of a discontinuous space (the cell centre of
// W3), of a field of an H(div) space (W2 or W2H: the metadata says ANY_SPACE_2). The components are zeroed, then
// jac . (sum of the field times the basis) / det J added. `transform` stands in for the kernel's geometry, topology,
// coord_system and scaled_radius scalars. (lfric_core sci_dg_convert_hdiv_field_kernel_mod.F90)
struct dg_convert_hdiv_field_kernel {
  static constexpr const char* name = "dg_convert_hdiv_field";
  static constexpr bool host_libm = true;  // calls libm (the Jacobian): CUDA's differ from glibc's in the last bit
  static constexpr auto meta_args =
      psy::args(psy::field_vector<3>(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),  // physical
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2)),                                 // computational
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),                       // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));                  // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(2), psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::ColumnFieldVector<r_def, 3>& physical,
                               const psy::in<>& computational, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis2, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi) const {
    const int ndf1 = physical.ndf(), ndf2 = computational.ndf(), ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int df = 0; df < ndf1; ++df)
      for (int k = 0; k < col.nlayers; ++k)
        for (int i = 0; i < 3; ++i) physical(i, df, k) = 0.0;
    for (int df = 0; df < ndf1; ++df)
      for (int k = 0; k < col.nlayers; ++k) {
        for (int dfx = 0; dfx < ndf_chi; ++dfx) {
          chi1_e[dfx] = chi(0, dfx, k);
          chi2_e[dfx] = chi(1, dfx, k);
          chi3_e[dfx] = chi(2, dfx, k);
        }
        r_def jac[3][3], dj;
        lfric::coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                                     diff_basis_chi, df, jac, dj);
        r_def vector_in[3] = {0.0, 0.0, 0.0};
        for (int df2 = 0; df2 < ndf2; ++df2)
          for (int i = 0; i < 3; ++i) vector_in[i] = vector_in[i] + computational(df2, k) * basis2(i, df2, df);
        for (int i = 0; i < 3; ++i) {
          r_def s = 0.0;
          for (int j = 0; j < 3; ++j) s = lfric::coords::matmul_step(s, jac[i][j], vector_in[j]);
          physical(i, df, k) = physical(i, df, k) + s / dj;
        }
      }
  }
};

// project_ws_to_w1_operator_kernel: the operator taking component `direction` (one-based; 3 is the vertical) of a
// vector in W3, in local (lon, lat, r) components on a sphere, to its weak projection on W1.
// `spherical` stands in for the kernel's geometry scalar. (lfric_core sci_project_ws_to_w1_operator_kernel_mod.F90)
struct project_ws_to_w1_operator_kernel {
  static constexpr const char* name = "project_ws_to_w1_operator";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::W1, psy::ANY_DISCONTINUOUS_SPACE(1)),  // projection_operator
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),                    // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)),                // panel_id
                psy::scalar(psy::GH_INTEGER, psy::GH_READ));                                            // direction
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W1, psy::GH_BASIS),
                                                psy::func(psy::ANY_DISCONTINUOUS_SPACE(1), psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  bool spherical = true;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& projection_operator,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const int direction,
                               const psy::Basis& basis_w1, const psy::Basis& basis_ws, const psy::Basis& basis_wx,
                               const psy::Basis& diff_basis_wx, const psy::Quadrature& qr) const {
    const int ndf_w1 = projection_operator.ndf_to(), ndf_ws = projection_operator.ndf_from(), ndf_wx = chi.ndf(),
              nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df_x = 0; df_x < ndf_wx; ++df_x) {
        chi1_e[df_x] = chi(0, df_x, k);
        chi2_e[df_x] = chi(1, df_x, k);
        chi3_e[df_x] = chi(2, df_x, k);
      }
      for (int df1 = 0; df1 < ndf_w1; ++df1)
        for (int dfs = 0; dfs < ndf_ws; ++dfs) projection_operator(k, df1, dfs) = 0.0;
      for (int qp_v = 0; qp_v < nqp_v; ++qp_v)
        for (int qp_h = 0; qp_h < nqp_h; ++qp_h) {
          const int p = qp_h + qp_v * nqp_h;
          r_def lon = 0.0, lat = 0.0, rad = 0.0;
          if (spherical) {
            r_def coords[3] = {0.0, 0.0, 0.0};
            for (int df_x = 0; df_x < ndf_wx; ++df_x) {
              coords[0] = coords[0] + chi1_e[df_x] * basis_wx(0, df_x, p);
              coords[1] = coords[1] + chi2_e[df_x] * basis_wx(0, df_x, p);
              coords[2] = coords[2] + chi3_e[df_x] * basis_wx(0, df_x, p);
            }
            lfric::kernels::chi2llr(transform, coords[0], coords[1], coords[2], ipanel, lon, lat, rad);
          }
          r_def jac[3][3], detj;
          lfric::coords::pointwise_coordinate_jacobian(transform, ndf_wx, chi1_e, chi2_e, chi3_e, ipanel, basis_wx,
                                                       diff_basis_wx, p, jac, detj);
          // pointwise_coordinate_jacobian_inverse
          const r_def idj = 1.0 / detj;
          r_def ji[3][3];
          ji[0][0] = (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) * idj;
          ji[0][1] = -(jac[0][1] * jac[2][2] - jac[0][2] * jac[2][1]) * idj;
          ji[0][2] = (jac[0][1] * jac[1][2] - jac[0][2] * jac[1][1]) * idj;
          ji[1][0] = -(jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) * idj;
          ji[1][1] = (jac[0][0] * jac[2][2] - jac[0][2] * jac[2][0]) * idj;
          ji[1][2] = -(jac[0][0] * jac[1][2] - jac[0][2] * jac[1][0]) * idj;
          ji[2][0] = (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]) * idj;
          ji[2][1] = -(jac[0][0] * jac[2][1] - jac[0][1] * jac[2][0]) * idj;
          ji[2][2] = (jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0]) * idj;
          for (int dfs = 0; dfs < ndf_ws; ++dfs) {
            r_def a3d[3] = {0.0, 0.0, 0.0};
            if (spherical) {
              r_def a3d_llr[3] = {0.0, 0.0, 0.0};
              a3d_llr[direction - 1] = basis_ws(0, dfs, p);
              lfric::kernels::sphere2cart_vector(a3d_llr, lon, lat, a3d);
            } else {
              a3d[direction - 1] = basis_ws(0, dfs, p);
            }
            for (int df1 = 0; df1 < ndf_w1; ++df1) {
              // v = MATMUL(TRANSPOSE(jac_inv), basis_w1(:, df1)) * detj
              r_def v[3];
              for (int i = 0; i < 3; ++i)
                v[i] = lfric::coords::matmul_transposed_dot<r_def>(
                           3, [&](const int j) { return ji[j][i]; }, [&](const int j) { return basis_w1(j, df1, p); }) *
                       detj;
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + v[i] * a3d[i];
              projection_operator(k, df1, dfs) =
                  projection_operator(k, df1, dfs) + qr.wqp_h(qp_h) * qr.wqp_v(qp_v) * dot;
            }
          }
        }
    }
  }
};

}  // namespace gungho_model::skeb_kernels
