// Finite-element kernels: building cell-local operators (mass matrices,
// divergence) and applying them to fields. Ports of the corresponding
// kernels in LFRic's components/science, each a functor with the Fortran's
// metadata (meta_args, meta_funcs, gh_shape), run by psy::invoke through the
// ops:: functions of science/operators.hpp.
//
// A kernel sees an operator as psy::in_operator / psy::out_operator, indexed
// (layer, df_to, df_from). Basis arrays at quadrature points are indexed
// (component, df, point) with point = qp_h + qp_v * nqp_h, i.e. horizontal
// points fastest.
//
// Loop nesting and the order of every floating-point operation follow the
// Fortran, because sums into shared dofs are not associative. The Fortran
// mass-matrix, curl and divergence kernels also take the scalars geometry,
// topology, coord_system and scaled_radius; here `transform` stands in.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/quadrature.hpp"
#include "science/coordinates.hpp"
#include "science/kernels.hpp"

namespace lfric::kernels {

using Matrix = lfric::View<r_def***>;
using ConstMatrix = lfric::View<const r_def***>;
using Weights = lfric::View<const r_def*>;

inline constexpr int max_nqp = 64;       // quadrature points per cell
inline constexpr int max_ndf_vector = 36; // W2 at element order 1
inline constexpr int max_ndf_w1 = 54;     // W1 at element order 1
inline constexpr int max_ndf_local = 12;  // largest matrix inverted locally (Wtheta at order 1)

// Quadrature weights on the device, and the points in kernel order.
struct QuadratureViews {
  int nqp_h = 0, nqp_v = 0;
  Weights wqp_h, wqp_v;
  std::vector<std::array<r_def, 3>> points;  // host, for evaluating basis functions
  std::vector<r_def> wqp_h_host, wqp_v_host;  // host copies of the weights

  QuadratureViews() = default;
  explicit QuadratureViews(const QuadratureXYoZ& q)
      : nqp_h(q.np_xy), nqp_v(q.np_z), wqp_h_host(q.weights_xy), wqp_v_host(q.weights_z) {
    lfric::View<r_def*> wh("wqp_h", nqp_h), wv("wqp_v", nqp_v);
    auto wh_host = Kokkos::create_mirror_view(wh);
    auto wv_host = Kokkos::create_mirror_view(wv);
    for (int i = 0; i < nqp_h; ++i) wh_host(i) = q.weights_xy[i];
    for (int i = 0; i < nqp_v; ++i) wv_host(i) = q.weights_z[i];
    Kokkos::deep_copy(wh, wh_host);
    Kokkos::deep_copy(wv, wv_host);
    wqp_h = wh;
    wqp_v = wv;
    for (int qp2 = 0; qp2 < nqp_v; ++qp2)
      for (int qp1 = 0; qp1 < nqp_h; ++qp1) points.push_back({q.points_x[qp1], q.points_y[qp1], q.points_z[qp2]});
  }
};

// Everything a kernel needs to evaluate the mesh geometry in a cell.
struct Geometry {
  ConstData chi1, chi2, chi3, panel_id;
  Dofmap map_chi, map_pid;
  int ndf_chi = 0;
  coords::ChiTransform transform;
};

// The coordinate dofs of layer k of a cell.
KOKKOS_INLINE_FUNCTION void gather_chi(const Geometry& g, const int cell, const int k, r_def* chi1_e, r_def* chi2_e,
                                       r_def* chi3_e) {
  for (int df = 0; df < g.ndf_chi; ++df) {
    chi1_e[df] = g.chi1(g.map_chi(cell, df) + k);
    chi2_e[df] = g.chi2(g.map_chi(cell, df) + k);
    chi3_e[df] = g.chi3(g.map_chi(cell, df) + k);
  }
}

// Port of compute_mass_matrix_w2_code: mm(df, df2) = integral of
// (J b_df).(J b_df2) / det J over the cell.
// (sci_compute_mass_matrix_kernel_w2_mod.F90, compute_mass_matrix_kernel_w2_type)
struct compute_mass_matrix_w2_kernel {
  static constexpr const char* name = "compute_mass_matrix_w2";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::ANY_W2, psy::ANY_W2),               // mm
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),                 // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));            // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_W2, psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& mm, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_w2, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Quadrature& qr) const {
    const int ndf_w2 = mm.ndf_from(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[max_nqp];
    r_def jb[max_nqp][max_ndf_vector][3];  // J b at each point
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p) {
        r_def jac[3][3];
        coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                               diff_basis_chi, p, jac, dj[p]);
        for (int df = 0; df < ndf_w2; ++df)
          for (int i = 0; i < 3; ++i) {
            r_def s = 0.0;
            for (int j = 0; j < 3; ++j) s = coords::matmul_step(s, jac[i][j], basis_w2(j, df, p));
            jb[p][df][i] = s;
          }
      }
      for (int df2 = 0; df2 < ndf_w2; ++df2) {
        for (int df = df2; df < ndf_w2; ++df) {  // the mass matrix is symmetric
          r_def sum = 0.0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + jb[p][df][i] * jb[p][df2][i];
              const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot / dj[p];
              sum = sum + integrand;
            }
          mm(k, df, df2) = sum;
        }
        for (int df = df2; df >= 0; --df) mm(k, df, df2) = mm(k, df2, df);
      }
    }
  }
};

// Port of compute_mass_matrix_w_scalar_code: mm(df, df2) = integral of
// b_df b_df2 det J.
// (sci_compute_mass_matrix_kernel_w_scalar_mod.F90, compute_mass_matrix_kernel_w_scalar_type)
// The matrix may be 32-bit: each integrand is formed in 64 bits, converted to
// the matrix's precision and summed there (LFRic's "r32r64" variant).
// With extended_mesh the panel is read from the first entry of the panel
// field, not from this cell's entry, as the Fortran kernel does
// (panel_id(1) against panel_id(map_pid(1))).
template <class Real>
struct compute_mass_matrix_w_scalar_kernel {
  static constexpr const char* name = "compute_mass_matrix_w_scalar";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(2), psy::ANY_SPACE(2)),   // mm
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),                 // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)),             // panel_id
                psy::scalar(psy::GH_LOGICAL, psy::GH_READ));                                         // extended_mesh
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(2), psy::GH_BASIS),
                                                psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& mm,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const bool extended_mesh,
                               const psy::Basis& basis, const psy::Basis& basis_chi, const psy::Basis& diff_basis_chi,
                               const psy::Quadrature& qr) const {
    const int ndf = mm.ndf_from(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(extended_mesh ? panel_id.dof(0) : panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[max_nqp];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p) {
        r_def jac[3][3];
        coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                               diff_basis_chi, p, jac, dj[p]);
      }
      for (int df2 = 0; df2 < ndf; ++df2) {
        for (int df = df2; df < ndf; ++df) {
          Real sum = 0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * basis(0, df, p) * basis(0, df2, p) * dj[p];
              sum = sum + static_cast<Real>(integrand);
            }
          mm(k, df, df2) = sum;
        }
        for (int df = df2; df >= 0; --df) mm(k, df, df2) = mm(k, df2, df);
      }
    }
  }
};

// Port of compute_mass_matrix_w1_code: mm(df, df2) = integral of
// (J^-T b_df).(J^-T b_df2) det J over the cell.
// (sci_compute_mass_matrix_kernel_w1_mod.F90, compute_mass_matrix_kernel_w1_type)
struct compute_mass_matrix_w1_kernel {
  static constexpr const char* name = "compute_mass_matrix_w1";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::W1, psy::W1),                       // mm
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)),                 // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));            // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS),
                                                psy::func(psy::W1, psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& mm, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_chi,
                               const psy::Basis& diff_basis_chi, const psy::Basis& basis_w1,
                               const psy::Quadrature& qr) const {
    const int ndf_w1 = mm.ndf_from(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[max_nqp];
    r_def jb[max_nqp][max_ndf_w1][3];  // J^-T b at each point
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p) {
        r_def jac[3][3], jac_inv[3][3];
        coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                               diff_basis_chi, p, jac, dj[p]);
        matrix_invert_3x3(jac, jac_inv);
        // MATMUL(TRANSPOSE(jac_inv), b): the library's transposed loop
        for (int df = 0; df < ndf_w1; ++df)
          for (int i = 0; i < 3; ++i)
            jb[p][df][i] = coords::matmul_transposed_dot<r_def>(
                3, [&](const int j) { return jac_inv[j][i]; }, [&](const int j) { return basis_w1(j, df, p); });
      }
      for (int df2 = 0; df2 < ndf_w1; ++df2) {
        for (int df = df2; df < ndf_w1; ++df) {  // the mass matrix is symmetric
          r_def sum = 0.0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + jb[p][df][i] * jb[p][df2][i];
              const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot * dj[p];
              sum = sum + integrand;
            }
          mm(k, df, df2) = sum;
        }
        for (int df = df2; df >= 0; --df) mm(k, df, df2) = mm(k, df2, df);
      }
    }
  }
};

// Port of compute_curl_operator_code: curl(df2, df1) = integral of
// (J b2_df2).(J curl(b1_df1)) / det J, from W1 to W2.
// (sci_compute_curl_operator_kernel_mod.F90, compute_curl_operator_kernel_type)
struct compute_curl_operator_kernel {
  static constexpr const char* name = "compute_curl_operator";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::W2, psy::W1),                       // curl
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),                 // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));            // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W2, psy::GH_BASIS), psy::func(psy::W1, psy::GH_DIFF_BASIS),
                                                psy::func(psy::ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& curl, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& basis_w2, const psy::Basis& diff_basis_w1,
                               const psy::Basis& basis_chi, const psy::Basis& diff_basis_chi,
                               const psy::Quadrature& qr) const {
    const int ndf_w2 = curl.ndf_to(), ndf_w1 = curl.ndf_from(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h,
              nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[max_nqp], jac[max_nqp][3][3];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p)
        coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, basis_chi,
                                               diff_basis_chi, p, jac[p], dj[p]);
      for (int df1 = 0; df1 < ndf_w1; ++df1)
        for (int df2 = 0; df2 < ndf_w2; ++df2) {
          r_def sum = 0.0;
          for (int qp2 = 0; qp2 < nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
              const int p = qp1 + qp2 * nqp_h;
              r_def v[3], dc[3];
              for (int i = 0; i < 3; ++i) {
                r_def a = 0.0, b = 0.0;
                for (int j = 0; j < 3; ++j) {
                  a = coords::matmul_step(a, jac[p][i][j], basis_w2(j, df2, p));
                  b = coords::matmul_step(b, jac[p][i][j], diff_basis_w1(j, df1, p));
                }
                v[i] = a;
                dc[i] = b;
              }
              r_def dot = 0.0;
              for (int i = 0; i < 3; ++i) dot = dot + v[i] * dc[i];
              const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * dot / dj[p];
              sum = sum + integrand;
            }
          curl(k, df2, df1) = sum;
        }
    }
  }
};

// Port of compute_div_operator_code with "rehabilitation" (the W3 basis
// absorbs the 1 / det J factor): div(df3, df2) = integral of b3_df3 div(b2_df2).
// (sci_compute_div_operator_kernel_mod.F90, compute_div_operator_kernel_type)
// Only the rehabilitated form is ported, so the Fortran's logical scalar
// `rehabilitate` (always .true. here) is not passed. The kernel reads no
// geometry, but the Fortran takes chi and panel_id (and their halo exchange,
// and chi's basis functions, come with them), so they stay in the metadata.
// The metadata names W2 as in the Fortran. gravity_wave's algorithms also pass
// it operators from W2V and W2H (gw_pressure_precon_alg_mod.x90, lines 228 and
// 238): PSyclone does not check that, psy::invoke does, so those calls use the
// same kernel with ANY_W2.
template <psy::SpaceId From>
struct compute_div_operator_kernel_on {
  static constexpr const char* name = "compute_div_operator";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::W3, From),                          // div
                psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),                 // chi
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(3)));            // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::W3, psy::GH_BASIS), psy::func(From, psy::GH_DIFF_BASIS),
                                                psy::func(psy::ANY_SPACE(1), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& div, const psy::in_vector<3>&,
                               const psy::in<>&, const psy::Basis& basis_w3, const psy::Basis& diff_basis_w2,
                               const psy::Basis&, const psy::Basis&, const psy::Quadrature& qr) const {
    const int ndf_w3 = div.ndf_to(), ndf_w2 = div.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df2 = 0; df2 < ndf_w2; ++df2)
        for (int df3 = 0; df3 < ndf_w3; ++df3) {
          r_def sum = 0.0;
          for (int qp2 = 0; qp2 < qr.nqp_v; ++qp2)
            for (int qp1 = 0; qp1 < qr.nqp_h; ++qp1) {
              const int p = qp1 + qp2 * qr.nqp_h;
              const r_def integrand = qr.wqp_h(qp1) * qr.wqp_v(qp2) * basis_w3(0, df3, p) * diff_basis_w2(0, df2, p);
              sum = sum + integrand;
            }
          div(k, df3, df2) = sum;
        }
  }
};
using compute_div_operator_kernel = compute_div_operator_kernel_on<psy::W2>;
using compute_div_operator_w2_family_kernel = compute_div_operator_kernel_on<psy::ANY_W2>;

// Port of mm_diagonal_kernel_code: adds each cell's matrix diagonal to a field.
// (sci_mm_diagonal_kernel_mod.F90, mm_diagonal_kernel_type)
template <class Real>
struct mm_diagonal_kernel {
  static constexpr const char* name = "mm_diagonal";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)),                            // mm_diag
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1), psy::ANY_SPACE(1)));   // mass_matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& mm_diag,
                               const psy::in_operator<Real>& mass_matrix) const {
    const int ndf = mm_diag.ndf();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < ndf; ++df) mm_diag(df, k) = mm_diag(df, k) + mass_matrix(k, df, df);
  }
};

// Port of matrix_invert_lu: inverse of an n by n matrix by LU factorisation
// without pivoting.
KOKKOS_INLINE_FUNCTION void matrix_invert_lu(const r_def a[max_ndf_local][max_ndf_local],
                                             r_def b[max_ndf_local][max_ndf_local], const int n) {
  r_def c[max_ndf_local][max_ndf_local], l[max_ndf_local][max_ndf_local], u[max_ndf_local][max_ndf_local];
  r_def x[max_ndf_local], y[max_ndf_local], z[max_ndf_local];
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      c[i][j] = a[i][j];
      l[i][j] = 0.0;
      u[i][j] = 0.0;
    }
    z[i] = 0.0;
  }
  for (int m = 0; m < n - 1; ++m)
    for (int i = m + 1; i < n; ++i) {
      const r_def coeff = -c[i][m] / c[m][m];
      l[i][m] = -coeff;
      for (int j = m + 1; j < n; ++j) c[i][j] = c[i][j] + coeff * c[m][j];
    }
  for (int i = 0; i < n; ++i) {
    l[i][i] = 1.0;
    for (int j = 0; j <= i; ++j) u[j][i] = c[j][i];
  }
  for (int m = 0; m < n; ++m) {
    z[m] = 1.0;
    y[0] = z[0];
    for (int i = 1; i < n; ++i) {
      y[i] = z[i];
      for (int j = 0; j < i; ++j) y[i] = y[i] - y[j] * l[i][j];
    }
    x[n - 1] = y[n - 1] / u[n - 1][n - 1];
    for (int i = n - 2; i >= 0; --i) {
      x[i] = y[i];
      for (int j = n - 1; j > i; --j) x[i] = x[i] - x[j] * u[i][j];
      x[i] = x[i] / u[i][i];
    }
    z[m] = 0.0;
    for (int i = 0; i < n; ++i) b[i][m] = x[i];
  }
}

// Port of invert_local_operator_code: inverts each cell's matrix.
// (sci_invert_local_operator_kernel_mod.F90, invert_local_operator_kernel_type)
struct invert_local_operator_kernel {
  static constexpr const char* name = "invert_local_operator";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1), psy::ANY_SPACE(1)),   // matrix_inv
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1), psy::ANY_SPACE(1)));   // matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<>& matrix_inv,
                               const psy::in_operator<>& matrix) const {
    const int ndf = matrix_inv.ndf_to();
    r_def a[max_ndf_local][max_ndf_local], b[max_ndf_local][max_ndf_local];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int i = 0; i < ndf; ++i)
        for (int j = 0; j < ndf; ++j) a[i][j] = matrix(k, i, j);
      matrix_invert_lu(a, b, ndf);
      for (int i = 0; i < ndf; ++i)
        for (int j = 0; j < ndf; ++j) matrix_inv(k, i, j) = b[i][j];
    }
  }
};

// The kernels below exist in LFRic once per precision. Here each is a
// template: every view passed to one call holds the same number type, and the
// arithmetic is done in that type.

// Port of operator_x_times_y_kernel_code: xy = x y in each cell (a MATMUL).
// (sci_operator_x_times_y_kernel_mod.F90, operator_x_times_y_kernel_type)
template <class Real>
struct operator_x_times_y_kernel {
  static constexpr const char* name = "operator_x_times_y";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1), psy::ANY_SPACE(2)),   // x_times_y
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1), psy::ANY_SPACE(3)),    // x
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(3), psy::ANY_SPACE(2)));   // y
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out_operator<Real>& x_times_y,
                               const psy::in_operator<Real>& x, const psy::in_operator<Real>& y) const {
    const int ndf1 = x_times_y.ndf_to(), ndf3 = x_times_y.ndf_from(), ndf2 = x.ndf_from();
    for (int k = 0; k < col.nlayers; ++k)
      for (int i = 0; i < ndf1; ++i)
        for (int j = 0; j < ndf3; ++j) {
          Real s = 0;
          for (int l = 0; l < ndf2; ++l) s = coords::matmul_step<Real>(s, x(k, i, l), y(k, l, j));
          x_times_y(k, i, j) = s;
        }
  }
};

// Port of matrix_vector_code: lhs += matrix x.
// (matrix_vector_kernel_mod.F90, matrix_vector_kernel_type)
template <class Real>
struct matrix_vector_kernel {
  static constexpr const char* name = "matrix_vector";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)),                            // lhs
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2)),                           // x
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1), psy::ANY_SPACE(2)));   // matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs, const psy::in<Real>& x,
                               const psy::in_operator<Real>& matrix) const {
    const int ndf1 = lhs.ndf(), ndf2 = x.ndf();
    for (int df2 = 0; df2 < ndf2; ++df2)
      for (int df = 0; df < ndf1; ++df)
        for (int k = 0; k < col.nlayers; ++k) lhs(df, k) = lhs(df, k) + matrix(k, df, df2) * x(df2, k);
  }
};

// Port of dg_matrix_vector_code: lhs = matrix x, for a discontinuous lhs.
// (dg_matrix_vector_kernel_mod.F90, dg_matrix_vector_kernel_type)
template <class Real>
struct dg_matrix_vector_kernel {
  static constexpr const char* name = "dg_matrix_vector";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),            // lhs
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),                           // x
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1),
                               psy::ANY_SPACE(1)));                                                  // matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& lhs, const psy::in<Real>& x,
                               const psy::in_operator<Real>& matrix) const {
    const int ndf1 = lhs.ndf(), ndf2 = x.ndf();
    for (int df1 = 0; df1 < ndf1; ++df1)
      for (int k = 0; k < col.nlayers; ++k) lhs(df1, k) = 0;
    for (int df2 = 0; df2 < ndf2; ++df2)
      for (int df1 = 0; df1 < ndf1; ++df1)
        for (int k = 0; k < col.nlayers; ++k) lhs(df1, k) = lhs(df1, k) + matrix(k, df1, df2) * x(df2, k);
  }
};

// Port of average_w2b_to_w2_code: a W2 field from a broken one (every cell with its own six face values). A side
// face gets the mean of its cells' values (the sum weighted by one over the number of cells sharing it); a face
// between two layers the mean of the value from below and the value from above.
// (sci_average_w2b_to_w2_kernel_mod.F90, average_w2b_to_w2_kernel_type)
struct average_w2b_to_w2_kernel {
  static constexpr const char* name = "average_w2b_to_w2";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),          // field_w2
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::W2broken),   // field_w2_broken
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::W2));        // rmultiplicity_w2
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& field_w2,
                               const psy::in<>& field_w2_broken, const psy::in<>& rmultiplicity_w2) const {
    constexpr int W = 0, S = 1, E = 2, N = 3, B = 4, T = 5;  // the reference cube's faces
    const int nlayers = col.nlayers;
    const int horizontal_dofs[4] = {N, E, S, W};
    // Loop over horizontal W2 DoFs
    for (int j = 0; j < 4; ++j) {
      const int df = horizontal_dofs[j];
      for (int k = 0; k < nlayers; ++k)
        field_w2(df, k) = field_w2(df, k) + rmultiplicity_w2(df, k) * field_w2_broken(df, k);
    }
    // Vertical DoFs: the bottom value, then the mean across each face between two layers, then the top value
    field_w2(B, 0) = field_w2_broken(B, 0);
    for (int k = 1; k < nlayers; ++k) field_w2(B, k) = 0.5 * (field_w2_broken(B, k) + field_w2_broken(T, k - 1));
    field_w2(T, nlayers - 1) = field_w2_broken(T, nlayers - 1);
  }
};

// Port of transpose_matrix_vector_code: lhs += matrix^T x. The matrix maps
// space 1 to space 2, so matrix is indexed (k, df2, df1). The product is a
// Fortran MATMUL of a transposed matrix, which has its own summation order.
// (transpose_matrix_vector_kernel_mod.F90, transpose_matrix_vector_kernel_type)
template <class Real>
struct transpose_matrix_vector_kernel {
  static constexpr const char* name = "transpose_matrix_vector";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)),                            // lhs
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2)),                           // x
                psy::operator_(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(2), psy::ANY_SPACE(1)));   // matrix
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& lhs, const psy::in<Real>& x,
                               const psy::in_operator<Real>& matrix) const {
    const int ndf1 = lhs.ndf(), ndf2 = x.ndf();
    Real lhs_e[max_ndf_w1];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df1 = 0; df1 < ndf1; ++df1)
        lhs_e[df1] = coords::matmul_transposed_dot<Real>(
            ndf2, [&](const int df2) { return matrix(k, df2, df1); }, [&](const int df2) { return x(df2, k); });
      for (int df1 = 0; df1 < ndf1; ++df1) lhs(df1, k) = lhs(df1, k) + lhs_e[df1];
    }
  }
};

// Port of enforce_bc_code: zeroes the dofs on the bottom and top of the domain.
// boundary_dofs(df, side) is 0 on the boundary and 1 elsewhere. PSyclone passes
// boundary_dofs to a kernel of this name (psy::invoke follows it).
// (sci_enforce_bc_kernel_mod.F90, enforce_bc_kernel_type)
template <class Real>
struct enforce_bc_kernel {
  static constexpr const char* name = "enforce_bc";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)));  // field
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& field,
                               const psy::BoundaryDofs& boundary_dofs) const {
    const int ndf = field.ndf();
    for (int df = 0; df < ndf; ++df) field(df, 0) = field(df, 0) * static_cast<Real>(boundary_dofs(df, 0));
    const int k = col.nlayers - 1;
    for (int df = 0; df < ndf; ++df) field(df, k) = field(df, k) * static_cast<Real>(boundary_dofs(df, 1));
  }
};

// matrix_vector_code on one column given raw views, for algorithms that loop
// by hand (semi_implicit.hpp's dg_inc_matrix_vector).
template <class Lhs, class X, class Mat>
KOKKOS_INLINE_FUNCTION void matrix_vector_code(const int cell, const int nlayers, const Lhs& lhs, const X& x,
                                               const Mat& matrix, const int /*ndf1*/, const Dofmap& map1,
                                               const int /*ndf2*/, const Dofmap& map2) {
  using Real = typename Lhs::non_const_value_type;
  matrix_vector_kernel<Real>{}(psy::Column{cell, nlayers}, psy::inout<Real>{lhs, map1, cell},
                               psy::in<Real>{x, map2, cell}, psy::in_operator<Real>{matrix, cell, nlayers});
}

// Port of edge_lump_w2_mass_matrix_code (sci_edge_lump_w2_mass_matrix_kernel_mod): in a cell at the edge of a
// non-periodic domain (a branch of its depth-1 CROSS2D stencil holds only the cell), each row of the W2 mass
// matrix is replaced by its sum on the diagonal. dummy_field is read only for its stencil.
struct edge_lump_w2_mass_matrix_kernel {
  static constexpr const char* name = "edge_lump_w2_mass_matrix";
  static constexpr auto meta_args =
      psy::args(psy::operator_(psy::GH_REAL, psy::GH_READWRITE, psy::ANY_W2, psy::ANY_W2),          // mm_w2
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_W2, psy::STENCIL(psy::CROSS2D)));    // dummy_field
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_operator<>& mm,
                               const psy::in_stencil2d<>& dummy_field) const {
    int min_size = dummy_field.size(0);
    for (int b = 1; b < 4; ++b) min_size = min_size < dummy_field.size(b) ? min_size : dummy_field.size(b);
    if (min_size != 1) return;
    const int ndf = mm.ndf_to();
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < ndf; ++df) {
        r_def row_sum = 0.0;
        for (int df2 = 0; df2 < ndf; ++df2) row_sum = row_sum + mm(k, df, df2);
        for (int df2 = 0; df2 < ndf; ++df2) mm(k, df, df2) = 0.0;
        mm(k, df, df) = row_sum;
      }
  }
};

}  // namespace lfric::kernels
