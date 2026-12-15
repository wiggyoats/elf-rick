// Kernels of the native W2 wind transport (wind_transport_alg with native_w2_wind_transport): the wind split into
// a horizontal W2H part and a vertical Wtheta part, each transported as a scalar, and the increments put back
// together as a W2 field.
#pragma once

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/ffsl.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"

namespace gungho_model::wind_ws {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::W2H;
using psy::Wtheta;
using psy::field;
using psy::field_vector;

enum { W = 0, S = 1, E = 2, N = 3, B = 4, T = 5 };

// split_w2_to_ws_kernel: the horizontal faces of the wind over their areas (the faces each cell owns), and the
// vertical wind at the Wtheta points with the slope of the levels taken out.
struct split_w2_to_ws_kernel {
  static constexpr const char* name = "split_w2_to_ws";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),     // uv
                field(GH_REAL, GH_WRITE, Wtheta),                         // w
                field(GH_REAL, GH_READ, W2),                              // uvw
                field(GH_REAL, GH_READ, ANY_SPACE(9)),                    // chi3
                field(GH_REAL, GH_READ, W2),                              // dA
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // face_selector_ew
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)));  // face_selector_ns
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto gh_evaluator_targets = psy::spaces(Wtheta);
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& uv, const psy::out<>& w,
                               const psy::in<>& uvw, const psy::in<>& chi3, const psy::in<>& da,
                               const psy::in<int>& face_selector_ew, const psy::in<int>& face_selector_ns,
                               const psy::Basis& diff_basis_wx) const {
    const int nlayers = col.nlayers;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      for (int k = 0; k < nlayers; ++k) uv(df, k) = uvw(df, k) / da(df, k);
    }
    for (int k = 1; k <= nlayers - 1; ++k) w(0, k) = uvw(B, k) / da(B, k);
    w(0, 0) = 0.0;
    w(0, nlayers) = 0.0;
    const int ndf_wx = chi3.ndf();
    for (int k = 0; k < nlayers; ++k) {
      r_def dx_z = 0.0, dy_z = 0.0, dz_z = 0.0;
      for (int df = 0; df < ndf_wx; ++df) {
        dx_z = dx_z + chi3(df, k) * diff_basis_wx(0, df, 0);
        dy_z = dy_z + chi3(df, k) * diff_basis_wx(1, df, 0);
        dz_z = dz_z + chi3(df, k) * diff_basis_wx(2, df, 0);
      }
      w(0, k) = w(0, k) + 0.5 / da(B, k) *
                              (dx_z / dz_z * (uvw(W, k) + uvw(E, k)) - dy_z / dz_z * (uvw(S, k) + uvw(N, k)));
    }
  }
};

// combine_ws_to_w2_kernel: the horizontal faces (those each cell owns) from the W2H field and the interior vertical
// faces from the Wtheta field; the top and bottom faces zero.
struct combine_ws_to_w2_kernel {
  static constexpr const char* name = "combine_ws_to_w2";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),     // uvw
                field(GH_REAL, GH_READ, W2H),                             // uv
                field(GH_REAL, GH_READ, Wtheta),                          // w
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),   // face_selector_ew
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(2)));  // face_selector_ns
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& uvw, const psy::in<>& uv,
                               const psy::in<>& w, const psy::in<int>& face_selector_ew,
                               const psy::in<int>& face_selector_ns) const {
    const int nlayers = col.nlayers;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      for (int k = 0; k < nlayers; ++k) uvw(df, k) = uv(df, k);
    }
    uvw(B, 0) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) uvw(B, k) = w(0, k);
    uvw(T, nlayers - 1) = 0.0;
  }
};

// apply_wind_metrics_kernel on a planar mesh: the wind times the face areas, with the slope of the levels put back
// into the vertical faces. (The spherical rotation to the departure points is not ported.)
struct apply_wind_metrics_planar_kernel {
  static constexpr const char* name = "apply_wind_metrics";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                        // metrics_uvw
                                              field(GH_REAL, GH_READ, W2),                       // uvw
                                              field(GH_REAL, GH_READ, W2),                       // dA
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)));  // chi
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& metrics, const psy::in<>& uvw,
                               const psy::in<>& da, const psy::in_vector<3>& chi, const psy::Basis& /*basis_wx*/,
                               const psy::Basis& diff_basis_wx) const {
    const int nlayers = col.nlayers;
    for (int df = 0; df < 5; ++df)  // (ndf_w2 - 1: not the top)
      for (int k = 0; k < nlayers; ++k) metrics(df, k) = uvw(df, k) * da(df, k);
    metrics(B, 0) = 0.0;
    const int ndf_wx = chi.ndf();
    for (int k = 1; k <= nlayers - 1; ++k) {
      r_def dx_z = 0.0, dy_z = 0.0, dz_z = 0.0;
      for (int df = 0; df < ndf_wx; ++df) {
        dx_z = dx_z + chi(2, df, k) * diff_basis_wx(0, df, B);
        dy_z = dy_z + chi(2, df, k) * diff_basis_wx(1, df, B);
        dz_z = dz_z + chi(2, df, k) * diff_basis_wx(2, df, B);
      }
      const r_def u_av = 0.25 * (metrics(W, k) + metrics(E, k) + metrics(W, k - 1) + metrics(E, k - 1));
      const r_def v_av = 0.25 * (metrics(S, k) + metrics(N, k) + metrics(S, k - 1) + metrics(N, k - 1));
      metrics(B, k) = metrics(B, k) - u_av * dx_z / dz_z + v_av * dy_z / dz_z;
    }
    metrics(T, nlayers - 1) = 0.0;
  }
};

// apply_wind_metrics_code on a limited area of the sphere (geometry spherical, topology not fully periodic): each
// face's increment, averaged from the faces around it (through a CROSS2D stencil of depth 1) into a (u, v, w)
// vector at the face, is rotated from its departure point (chi1_d, chi2_d: the transported longitude and latitude
// at the W2 nodes) to the face, then scaled by the face's area; the bottom faces as in the planar kernel.
struct apply_wind_metrics_lonlat_kernel {
  static constexpr const char* name = "apply_wind_metrics";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_INC, W2),                                          // metrics_uvw
                field(GH_REAL, GH_READ, W2, psy::STENCIL(psy::CROSS2D)),             // uvw
                field(GH_REAL, GH_READ, W2),                                         // dA
                field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),                     // chi
                field(GH_REAL, GH_READ, W2),                                         // chi1_d
                field(GH_REAL, GH_READ, W2));                                        // chi2_d
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), psy::GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& metrics,
                               const psy::in_stencil2d<>& uvw, const psy::in<>& da, const psy::in_vector<3>& chi,
                               const psy::in<>& chi1_d, const psy::in<>& chi2_d, const psy::Basis& basis_wx,
                               const psy::Basis& diff_basis_wx) const {
    const int nlayers = col.nlayers;
    const int ndf_wx = chi.ndf();
    constexpr int dir[5] = {0, 1, 0, 1, 2};
    int d[4];
    for (int b = 0; b < 4; ++b) d[b] = (uvw.size(b) < 2 ? uvw.size(b) : 2) - 1;
    const auto id = [&](const int df, const int i, const int branch) { return uvw.index(branch, i, df); };
    // av_ids(component, 1:4, face) of the Fortran
    int av[3][4][5];
    for (int j = 0; j < 4; ++j) {
      av[0][j][W] = id(W, 0, 0);
      av[1][j][S] = id(S, 0, 0);
      av[0][j][E] = id(E, 0, 0);
      av[1][j][N] = id(N, 0, 0);
      av[2][j][B] = id(B, 0, 0);
    }
    const int sides[4] = {W, S, E, N};
    for (int f = 0; f < 4; ++f) {
      const int face = sides[f];
      if (face == W || face == E) {
        const int a[4] = {id(S, 0, 0), id(N, 0, 0), id(S, d[f], f), id(N, d[f], f)};
        for (int j = 0; j < 4; ++j) av[1][j][face] = a[j];
      } else {
        const int a[4] = {id(W, 0, 0), id(E, 0, 0), id(W, d[f], f), id(E, d[f], f)};
        for (int j = 0; j < 4; ++j) av[0][j][face] = a[j];
      }
      const int c[4] = {id(B, 0, 0), id(B, d[f], f), id(B, 0, 0) + 1, id(B, d[f], f) + 1};
      for (int j = 0; j < 4; ++j) av[2][j][face] = c[j];
    }
    {
      const int a[4] = {id(W, 0, 0), id(E, 0, 0), id(W, 0, 0) - 1, id(E, 0, 0) - 1};
      const int b[4] = {id(S, 0, 0), id(N, 0, 0), id(S, 0, 0) - 1, id(N, 0, 0) - 1};
      for (int j = 0; j < 4; ++j) {
        av[0][j][B] = a[j];
        av[1][j][B] = b[j];
      }
    }
    for (int df = 0; df < 5; ++df) {  // (ndf_w2 - 1: not the top)
      r_def chi_uvw[2] = {0.0, 0.0};
      for (int dfx = 0; dfx < ndf_wx; ++dfx) {
        chi_uvw[0] = chi_uvw[0] + chi(0, dfx, 0) * basis_wx(0, dfx, df);
        chi_uvw[1] = chi_uvw[1] + chi(1, dfx, 0) * basis_wx(0, dfx, df);
      }
      const int kmin = df == B ? 1 : 0;
      for (int k = kmin; k < nlayers; ++k) {
        const r_def chi_d_uvw[2] = {chi1_d(df, k), chi2_d(df, k)};
        const r_def deltaAD = chi_uvw[0] - chi_d_uvw[0];
        r_def rot_mat[3][3];
        rot_mat[0][0] = psy::cos(deltaAD);
        rot_mat[0][1] = psy::sin(chi_d_uvw[1]) * psy::sin(deltaAD);
        rot_mat[0][2] = -psy::cos(chi_d_uvw[1]) * psy::sin(deltaAD);
        rot_mat[1][0] = -psy::sin(chi_uvw[1]) * psy::sin(deltaAD);
        rot_mat[1][1] = psy::cos(chi_uvw[1]) * psy::cos(chi_d_uvw[1]) +
                        psy::sin(chi_uvw[1]) * psy::sin(chi_d_uvw[1]) * psy::cos(deltaAD);
        rot_mat[1][2] = psy::cos(chi_uvw[1]) * psy::sin(chi_d_uvw[1]) -
                        psy::sin(chi_uvw[1]) * psy::cos(chi_d_uvw[1]) * psy::cos(deltaAD);
        rot_mat[2][0] = psy::cos(chi_uvw[1]) * psy::sin(deltaAD);
        rot_mat[2][1] = psy::sin(chi_uvw[1]) * psy::cos(chi_d_uvw[1]) -
                        psy::cos(chi_uvw[1]) * psy::sin(chi_d_uvw[1]) * psy::cos(deltaAD);
        rot_mat[2][2] = psy::sin(chi_uvw[1]) * psy::sin(chi_d_uvw[1]) +
                        psy::cos(chi_uvw[1]) * psy::cos(chi_d_uvw[1]) * psy::cos(deltaAD);
        r_def uvw_rhs[3] = {0.0, 0.0, 0.0};
        for (int j = 0; j < 4; ++j) {
          uvw_rhs[0] = uvw_rhs[0] + 0.25 * uvw.data(av[0][j][df] + k);
          uvw_rhs[1] = uvw_rhs[1] - 0.25 * uvw.data(av[1][j][df] + k);
          uvw_rhs[2] = uvw_rhs[2] + 0.25 * uvw.data(av[2][j][df] + k);
        }
        r_def uvw_lhs[3];
        lfric::coords::matvec3(rot_mat, uvw_rhs, uvw_lhs);
        uvw_lhs[1] = -uvw_lhs[1];
        metrics(df, k) = uvw_lhs[dir[df]] * da(df, k);
      }
    }
    metrics(B, 0) = 0.0;
    metrics(T, nlayers - 1) = 0.0;
    metrics(B, 0) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      r_def dx_z = 0.0, dy_z = 0.0, dz_z = 0.0;
      for (int df = 0; df < ndf_wx; ++df) {
        dx_z = dx_z + chi(2, df, k) * diff_basis_wx(0, df, B);
        dy_z = dy_z + chi(2, df, k) * diff_basis_wx(1, df, B);
        dz_z = dz_z + chi(2, df, k) * diff_basis_wx(2, df, B);
      }
      const r_def u_av = 0.25 * (metrics(W, k) + metrics(E, k) + metrics(W, k - 1) + metrics(E, k - 1));
      const r_def v_av = 0.25 * (metrics(S, k) + metrics(N, k) + metrics(S, k - 1) + metrics(N, k - 1));
      metrics(B, k) = metrics(B, k) - u_av * dx_z / dz_z + v_av * dy_z / dz_z;
    }
    metrics(T, nlayers - 1) = 0.0;
  }
};

}  // namespace gungho_model::wind_ws
