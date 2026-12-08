// Kernels of LFRic's semi-Lagrangian transport in advective form (horizontal
// part), the viscosity of mixing_alg and the consistent vertical wind: each a
// functor carrying the Fortran kernel's metadata, with an operator() for one
// column, run by psy::invoke. See ffsl.cpp for the algorithms that call
// them, ffsl_kernels.hpp for the FFSL kernels.
#pragma once

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/ffsl_kernels.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::ffsl_k {

using psy::CROSS;
using psy::CROSS2D;
using psy::GH_DIFF_BASIS;
using psy::STENCIL;

// Port of crosses_rotated_panel_edge. `direction` is W (x) or S (y).
KOKKOS_INLINE_FUNCTION bool crosses_rotated_panel_edge(const int edge_dist_left, const int edge_dist_right,
                                                       const int extent_size, const int panel_id,
                                                       const int direction) {
  bool consider_left = edge_dist_left > 0 && edge_dist_left < extent_size + 1;
  bool consider_right = edge_dist_right > 0 && edge_dist_right < extent_size + 1;
  consider_left = consider_left && psy::abs(rotated_panel_neighbour(panel_id, direction)) > 0;
  consider_right = consider_right && psy::abs(rotated_panel_neighbour(panel_id, direction + 2)) > 0;
  return consider_left || consider_right;
}

// ============================================================================
// Horizontal semi-Lagrangian transport (the 1D parts of the kernels)
// ============================================================================

inline constexpr int hsl_maxl = 96;  // points in a column
inline constexpr int hsl_maxs = 33;  // cells in a one-dimensional stencil

using Data = Kokkos::View<r_def*>;
using ConstData = Kokkos::View<const r_def*>;

// The displacement of each point of a column along one axis, from the W2H
// departure distances of the cell's two faces along it.
KOKKOS_INLINE_FUNCTION void hsl_displacement(r_def* disp, const psy::in<>& dep, const int dl, const int dr,
                                             const int nl, const int nlayers, const bool wtheta,
                                             const r_def direction) {
  if (!wtheta) {
    for (int k = 0; k < nl; ++k) disp[k] = 0.5 * direction * (dep(dl, k) + dep(dr, k));
  } else {
    disp[0] = 0.5 * direction * (dep(dl, 0) + dep(dr, 0));
    if (nlayers > 1)
      for (int k = 1; k <= nl - 2; ++k)
        disp[k] = 0.25 * direction * (((dep(dl, k - 1) + dep(dl, k)) + dep(dr, k - 1)) + dep(dr, k));
    disp[nl - 1] = 0.5 * direction * (dep(dl, nl - 2) + dep(dr, nl - 2));
  }
}

// Port of horizontal_linear_sl_1d. smap is indexed by the relative cell + me.
KOKKOS_INLINE_FUNCTION void hsl_linear_1d(const Data& out, const ConstData& field, const int base, const int* smap,
                                          const int me, const int extent_l, const int extent_r, const r_def* disp,
                                          const int nl) {
  for (int k = 0; k < nl; ++k) {
    const int int_disp = static_cast<int>(disp[k]);
    const r_def xx = psy::abs(disp[k] - static_cast<r_def>(int_disp));
    const int sign_disp = static_cast<int>(psy::copysign(1.0, disp[k]));
    const int rel_idx_hi = -sign_disp - int_disp;
    r_def fl[2];
    for (int j = 1; j <= 2; ++j) {
      const int rel = psy::min(extent_r, psy::max(-extent_l, rel_idx_hi + (2 - j) * sign_disp));
      fl[j - 1] = field(smap[rel + me] + k);
    }
    out(base + k) = -((xx - 1.0) * fl[0]) + xx * fl[1];
  }
}

// Port of horizontal_cubic_sl_1d (sphere = false) and
// horizontal_cubic_sl_sphere_1d (sphere = true, with the rotated-edge
// distances rot_l, rot_r and the swapped field).
KOKKOS_INLINE_FUNCTION void hsl_cubic_1d(const Data& increment, const ConstData& field, const ConstData& field_swapped,
                                         const bool sphere, const int rot_l, const int rot_r, const int base,
                                         const int* smap, const int me, const int extent_l, const int extent_r,
                                         const r_def* disp, const int nl, const int monotone) {
  constexpr r_def x0 = 0.0, x1 = 1.0, x2 = 2.0, x3 = 3.0;
  constexpr r_def den0 = 1.0 / ((x0 - x1) * (x0 - x2) * (x0 - x3));
  constexpr r_def den1 = 1.0 / ((x1 - x0) * (x1 - x2) * (x1 - x3));
  constexpr r_def den2 = 1.0 / ((x2 - x0) * (x2 - x1) * (x2 - x3));
  constexpr r_def den3 = 1.0 / ((x3 - x0) * (x3 - x1) * (x3 - x2));
  for (int k = 0; k < nl; ++k) {
    const int int_disp = static_cast<int>(disp[k]);
    const r_def xx = 1.0 + psy::abs(disp[k] - static_cast<r_def>(int_disp));
    const int sign_disp = static_cast<int>(psy::copysign(1.0, disp[k]));
    const int rel_idx_hi_p = -2 * sign_disp - int_disp;
    r_def fl[4];
    for (int j = 1; j <= 4; ++j) {
      const int rel = psy::min(extent_r, psy::max(-extent_l, rel_idx_hi_p + (4 - j) * sign_disp));
      const int f_idx = smap[rel + me] + k;
      if (sphere) {
        const int sa = rel - rot_l - 1 >= 0 ? 1 : -1, sb = rot_r - rel - 1 >= 0 ? 1 : -1;
        const r_def swap_switch = static_cast<r_def>(1 - (1 + sa) * (1 + sb) / 4);
        fl[j - 1] = (1.0 - swap_switch) * field(f_idx) + swap_switch * field_swapped(f_idx);
      } else {
        fl[j - 1] = field(f_idx);
      }
    }
    r_def out = (xx - x1) * (xx - x2) * (xx - x3) * den0 * fl[0] + (xx - x0) * (xx - x2) * (xx - x3) * den1 * fl[1] +
                (xx - x0) * (xx - x1) * (xx - x3) * den2 * fl[2] + (xx - x0) * (xx - x1) * (xx - x2) * den3 * fl[3];
    if (monotone == 4 || monotone == 5) {
      r_def q_min, q_max;
      if (monotone == 4) {
        q_min = fl[2] < fl[1] ? fl[2] : fl[1];
        q_max = fl[2] > fl[1] ? fl[2] : fl[1];
      } else {
        q_min = fl[0];
        q_max = fl[0];
        for (int j = 1; j < 4; ++j) {
          q_min = fl[j] < q_min ? fl[j] : q_min;
          q_max = fl[j] > q_max ? fl[j] : q_max;
        }
      }
      const r_def lo = out > q_min ? out : q_min;
      out = lo < q_max ? lo : q_max;
    } else if (monotone == 6) {
      out = out > 0.0 ? out : 0.0;
    }
    increment(base + k) = out - field(base + k);
  }
}

// The one-dimensional stencil of a cell along x (W, cell, E) or y (S, cell,
// N): map[rel + me] is the index of the bottom value of the column rel cells
// along, for rel = -extent_l .. extent_r.
KOKKOS_INLINE_FUNCTION void hsl_stencil_1d(int* map, const psy::in_stencil2d<>& f, const int me, const int left,
                                           const int right, int& extent_l, int& extent_r) {
  extent_l = f.size(left) - 1;
  extent_r = f.size(right) - 1;
  for (int i = -extent_l; i <= 0; ++i) map[i + me] = f.index(left, -i, 0);
  for (int i = 1; i <= extent_r; ++i) map[i + me] = f.index(right, i, 0);
}

// horizontal_linear_sl_kernel: both directions' linear interpolations of one
// field, for a W3 or Wtheta field. The stencil's maximum branch length (the
// Fortran's stencil_max) is a member.
struct horizontal_linear_sl_kernel {
  static constexpr const char* name = "horizontal_linear_sl";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                    // field_out_x
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                    // field_out_y
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),   // field
      field(GH_REAL, GH_READ, W2H));                                           // dep_pts
  static constexpr auto operates_on = CELL_COLUMN;
  int me;  // the stencil extent the algorithm gave field
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field_out_x, const psy::out<>& field_out_y,
                               const psy::in_stencil2d<>& field, const psy::in<>& dep_pts) const {
    const int nlayers = col.nlayers;
    const int nl = nlayers + field_out_x.ndf() - 1;  // nlayers for W3, nlayers + 1 for Wtheta
    const bool wtheta = field_out_x.ndf() == 2;
    int mx[hsl_maxs], my[hsl_maxs];
    int xl, xr, yl, yr;
    hsl_stencil_1d(mx, field, me, face_W, face_E, xl, xr);
    hsl_stencil_1d(my, field, me, face_S, face_N, yl, yr);
    const int base = field_out_x.index(0);
    r_def disp[hsl_maxl];
    hsl_displacement(disp, dep_pts, face_W, face_E, nl, nlayers, wtheta, 1.0);
    hsl_linear_1d(field_out_x.data, field.data, base, mx, me, xl, xr, disp, nl);
    hsl_displacement(disp, dep_pts, face_S, face_N, nl, nlayers, wtheta, -1.0);
    hsl_linear_1d(field_out_y.data, field.data, base, my, me, yl, yr, disp, nl);
  }
};

// horizontal_cubic_sl_sphere_kernel: both directions' cubic interpolations,
// taking the change of direction across a panel edge into account.
struct horizontal_cubic_sl_sphere_kernel {
  static constexpr const char* name = "horizontal_cubic_sl_sphere";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(9)),                    // increment_x
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(9)),                    // increment_y
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS2D)),   // field_x
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS2D)),   // field_y
      field(GH_REAL, GH_READ, W2H),                                            // dep_pts
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),                     // panel_id
      field_vector<4>(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),        // panel_edge_dist W, E, S, N
      scalar(GH_INTEGER, GH_READ));                                            // monotone
  static constexpr auto operates_on = CELL_COLUMN;
  int me;  // the stencil extent the algorithm gave field_x and field_y
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& increment_x, const psy::out<>& increment_y,
                               const psy::in_stencil2d<>& field_x, const psy::in_stencil2d<>& field_y,
                               const psy::in<>& dep_pts, const psy::in<>& panel_id,
                               const psy::in_vector<4, int>& panel_edge_dist, const int monotone) const {
    const int nlayers = col.nlayers;
    const int nl = nlayers + increment_x.ndf() - 1;  // nlayers for W3, nlayers + 1 for Wtheta
    const bool wtheta = increment_x.ndf() == 2;
    int mx[hsl_maxs], my[hsl_maxs];
    int xl, xr, yl, yr;
    hsl_stencil_1d(mx, field_x, me, face_W, face_E, xl, xr);
    hsl_stencil_1d(my, field_y, me, face_S, face_N, yl, yr);
    const int base = increment_x.index(0);
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const int dW = panel_edge_dist(ped_W, 0, 0), dE = panel_edge_dist(ped_E, 0, 0), dS = panel_edge_dist(ped_S, 0, 0),
              dN = panel_edge_dist(ped_N, 0, 0);
    r_def disp[hsl_maxl];
    // x direction: the y-advanced field along x; swapped with the x-advanced one
    {
      const bool sph = crosses_rotated_panel_edge(dW, dE, psy::max(xl, xr), ipanel, face_W);
      int rot_l = -FAR_AWAY, rot_r = FAR_AWAY;
      if (psy::abs(rotated_panel_neighbour(ipanel, face_W)) > 0) rot_l = -psy::abs(dW);
      if (psy::abs(rotated_panel_neighbour(ipanel, face_E)) > 0) rot_r = psy::abs(dE);
      hsl_displacement(disp, dep_pts, face_W, face_E, nl, nlayers, wtheta, 1.0);
      hsl_cubic_1d(increment_x.data, field_y.data, field_x.data, sph, rot_l, rot_r, base, mx, me, xl, xr, disp, nl,
                   monotone);
    }
    {
      const bool sph = crosses_rotated_panel_edge(dS, dN, psy::max(yl, yr), ipanel, face_S);
      int rot_l = -FAR_AWAY, rot_r = FAR_AWAY;
      if (psy::abs(rotated_panel_neighbour(ipanel, face_S)) > 0) rot_l = -psy::abs(dS);
      if (psy::abs(rotated_panel_neighbour(ipanel, face_N)) > 0) rot_r = psy::abs(dN);
      hsl_displacement(disp, dep_pts, face_S, face_N, nl, nlayers, wtheta, -1.0);
      hsl_cubic_1d(increment_y.data, field_x.data, field_y.data, sph, rot_l, rot_r, base, my, me, yl, yr, disp, nl,
                   monotone);
    }
  }
};

// horizontal_cubic_sl_metric_kernel: the horizontal advection of height
// (theta_metrics) by upwind cubic reconstruction on a depth-2 2D cross. The
// stencil's maximum branch length (stencil_max) is a member.
struct horizontal_cubic_sl_metric_kernel {
  static constexpr const char* name = "horizontal_cubic_sl_metric";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),                   // increment
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),  // z
      field(GH_REAL, GH_READ, W2H));                                          // wind
  static constexpr auto operates_on = CELL_COLUMN;
  int stencil_max;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& increment, const psy::in_stencil2d<>& z,
                               const psy::in<>& wind) const {
    const int nlayers = col.nlayers;
    constexpr r_def b0 = -1.0 / 6.0, b1 = 5.0 / 6.0, b2 = 2.0 / 6.0, c1 = 2.0 / 6.0, c2 = 5.0 / 6.0, c3 = -1.0 / 6.0;
    int d2[4], d3[4];
    for (int d = 0; d < 4; ++d) {
      d2[d] = 0;  // (1-based 1: the cell itself)
      d3[d] = 0;
      if (z.size(d) == stencil_max) {
        d2[d] = 1;
        d3[d] = 2;
      }
    }
    // z at cell i of branch br (W, S, E, N = 0..3), level k
    const auto zz = [&](const int i, const int br, const int k) { return z(br, i, 0, k); };
    for (int k = 0; k <= nlayers; ++k) {
      const int km = k - 1 > 0 ? k - 1 : 0;
      const int kp = nlayers - 1 < k ? nlayers - 1 : k;
      const r_def um = 0.5 * (wind(0, km) + wind(0, kp));
      const r_def up = 0.5 * (wind(2, km) + wind(2, kp));
      const r_def vm = -0.5 * (wind(1, km) + wind(1, kp));
      const r_def vp = -0.5 * (wind(3, km) + wind(3, kp));
      r_def z_l, z_r;
      if (um > 0.0)
        z_l = b0 * zz(d3[0], 0, k) + b1 * zz(d2[0], 0, k) + b2 * zz(0, 0, k);
      else
        z_l = c1 * zz(d2[0], 0, k) + c2 * zz(0, 0, k) + c3 * zz(d2[2], 2, k);
      if (up > 0.0)
        z_r = b0 * zz(d2[0], 0, k) + b1 * zz(0, 0, k) + b2 * zz(d2[2], 2, k);
      else
        z_r = c1 * zz(0, 2, k) + c2 * zz(d2[2], 2, k) + c3 * zz(d3[2], 2, k);
      const r_def dzdx = (z_r - z_l);
      if (vm > 0.0)
        z_l = b0 * zz(d3[1], 1, k) + b1 * zz(d2[1], 1, k) + b2 * zz(0, 1, k);
      else
        z_l = c1 * zz(d2[1], 1, k) + c2 * zz(0, 1, k) + c3 * zz(d2[3], 3, k);
      if (vp > 0.0)
        z_r = b0 * zz(d2[1], 1, k) + b1 * zz(0, 1, k) + b2 * zz(d2[3], 3, k);
      else
        z_r = c1 * zz(0, 3, k) + c2 * zz(d2[3], 3, k) + c3 * zz(d3[3], 3, k);
      const r_def dzdy = (z_r - z_l);
      increment(0, k) = 0.5 * (um + up) * dzdx + 0.5 * (vm + vp) * dzdy;
    }
  }
};

// ============================================================================
// Viscosity and the consistent vertical wind
// ============================================================================

// tracer_viscosity_kernel: mu times the second differences of a Wtheta field.
struct tracer_viscosity_kernel {
  static constexpr const char* name = "tracer_viscosity";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),                       // dtheta
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),        // theta
                                              field(GH_REAL, GH_READ, W2),                            // dx_at_w2
                                              scalar(GH_REAL, GH_READ));                              // mu
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& dtheta, const psy::in_stencil<>& theta,
                               const psy::in<>& dx_at_w2, const r_def mu) const {
    const int nlayers = col.nlayers;
    if (theta.size() < 5) {
      for (int k = 0; k <= nlayers; ++k) dtheta(0, k) = 0.0;
      return;
    }
    const auto q = [&](const int s, const int k) { return theta(s, 0, k); };
    const auto w = [&](const int f, const int k) { return dx_at_w2(f, k); };
    const auto value = [&](const int k, const int kd, const int km, const int kp) {
      const r_def ax = 2.0 / (w(0, kd) + w(2, kd)), ay = 2.0 / (w(1, kd) + w(3, kd)), az = w(4, kd);
      const r_def idx2 = ax * ax, idy2 = ay * ay, idz2 = 1.0 / (az * az);
      const r_def d2dx = (q(1, k) - 2.0 * q(0, k) + q(3, k)) * idx2;
      const r_def d2dy = (q(2, k) - 2.0 * q(0, k) + q(4, k)) * idy2;
      const r_def d2dz = (q(0, kp) - 2.0 * q(0, k) + q(0, km)) * idz2;
      return mu * (d2dx + d2dy + d2dz);
    };
    dtheta(0, 0) = value(0, 0, 0, 1);
    for (int k = 1; k <= nlayers - 1; ++k) dtheta(0, k) = value(k, k, k - 1, k + 1);
    dtheta(0, nlayers) = value(nlayers, nlayers - 1, nlayers - 1, nlayers);
  }
};

// momentum_viscosity_kernel: mu times the second differences of a W2 wind, on
// the faces the face selectors give this cell, and at interior vertical faces.
struct momentum_viscosity_kernel {
  static constexpr const char* name = "momentum_viscosity";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),                // u_inc
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(CROSS)),  // u_n
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(CROSS)),  // dx_at_w2
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),               // face_selector_ew
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),               // face_selector_ns
                scalar(GH_REAL, GH_READ));                                            // viscosity_mu
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& u_inc, const psy::in_stencil<>& u_n,
                               const psy::in_stencil<>& dx_at_w2, const psy::in<int>& face_selector_ew,
                               const psy::in<int>& face_selector_ns, const r_def viscosity_mu) const {
    const int nlayers = col.nlayers;
    if (u_n.size() < 5) return;
    const auto un_ = [&](const int f, const int s, const int k) { return u_n(s, f, k); };
    const auto dxs = [&](const int f, const int s, const int k) { return dx_at_w2(s, f, k); };
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);  // 0..3
      const int nb = df + 1;                              // the stencil cell across face df
      const auto inv = [&](const int k, r_def& ix2, r_def& iy2, r_def& iz2) {
        const r_def az = 2.0 / (dxs(4, 0, k) + dxs(4, nb, k));
        iz2 = az * az;
        if (df == 0 || df == 2) {
          const r_def a = dxs(df, 0, k);
          ix2 = 1.0 / (a * a);
          const r_def ay = 4.0 / (dxs(1, 0, k) + dxs(3, 0, k) + dxs(1, nb, k) + dxs(3, nb, k));
          iy2 = ay * ay;
        } else {
          const r_def ax = 4.0 / (dxs(0, 0, k) + dxs(2, 0, k) + dxs(0, nb, k) + dxs(2, nb, k));
          ix2 = ax * ax;
          const r_def a = dxs(df, 0, k);
          iy2 = 1.0 / (a * a);
        }
      };
      const auto value = [&](const int k, const int km, const int kp) {
        r_def ix2, iy2, iz2;
        inv(k, ix2, iy2, iz2);
        const r_def d2dx = (un_(df, 1, k) - 2.0 * un_(df, 0, k) + un_(df, 3, k)) * ix2;
        const r_def d2dy = (un_(df, 2, k) - 2.0 * un_(df, 0, k) + un_(df, 4, k)) * iy2;
        const r_def d2dz = (un_(df, 0, kp) - 2.0 * un_(df, 0, k) + un_(df, 0, km)) * iz2;
        return viscosity_mu * (d2dx + d2dy + d2dz);
      };
      u_inc(df, 0) = value(0, 0, 1);
      for (int k = 1; k <= nlayers - 2; ++k) u_inc(df, k) = value(k, k - 1, k + 1);
      u_inc(df, nlayers - 1) = value(nlayers - 1, nlayers - 2, nlayers - 1);
    }
    // the vertical wind at interior levels (bottom faces of layers 1..)
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def ax = 2.0 / (dxs(0, 0, k) + dxs(2, 0, k)), ay = 2.0 / (dxs(1, 0, k) + dxs(3, 0, k));
      const r_def az = dxs(4, 0, k);
      const r_def idx2 = ax * ax, idy2 = ay * ay, idz2 = 1.0 / (az * az);
      const r_def d2dx = (un_(4, 1, k) - 2.0 * un_(4, 0, k) + un_(4, 3, k)) * idx2;
      const r_def d2dy = (un_(4, 2, k) - 2.0 * un_(4, 0, k) + un_(4, 4, k)) * idy2;
      const r_def d2dz = (un_(5, 0, k) - 2.0 * un_(4, 0, k) + un_(4, 0, k - 1)) * idz2;
      u_inc(4, k) = viscosity_mu * (d2dx + d2dy + d2dz);
    }
  }
};

// consistent_wind_kernel: w += (u . grad z - theta_metrics) / dz at interior
// levels, with the horizontal wind averaged to the W2V nodes.
struct consistent_wind_kernel {
  static constexpr const char* name = "consistent_wind";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W2V),      // wind_v
                                              field(GH_REAL, GH_READ, W2),            // wind
                                              field(GH_REAL, GH_READ, Wtheta),        // theta_metrics
                                              field(GH_REAL, GH_READ, ANY_SPACE(9)));  // height
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS), psy::func(ANY_SPACE(9), GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr int max_layers = 512;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& wind_v, const psy::in<>& wind,
                               const psy::in<>& theta_metrics, const psy::in<>& height, const psy::Basis& basis_w2,
                               const psy::Basis& diff_basis_wx) const {
    const int nlayers = col.nlayers;
    const int ndf_wx = height.ndf();
    r_def u_av[2][max_layers];
    for (int k = 0; k <= nlayers; ++k) u_av[0][k] = u_av[1][k] = 0.0;
    for (int k = 0; k < nlayers; ++k)
      for (int df = 0; df < 4; ++df) {
        const r_def ud = wind(df, k);
        for (int i = 0; i < 2; ++i) {
          u_av[i][k] = u_av[i][k] + ud * basis_w2(i, df, 0);
          u_av[i][k + 1] = u_av[i][k + 1] + ud * basis_w2(i, df, 1);
        }
      }
    for (int k = 1; k <= nlayers - 1; ++k)
      for (int i = 0; i < 2; ++i) u_av[i][k] = 0.5 * u_av[i][k];
    for (int k = 1; k <= nlayers - 1; ++k) {
      r_def dz = 0.0, dzdx = 0.0, dzdy = 0.0;
      for (int df = 0; df < ndf_wx; ++df) {
        const r_def h = height(df, k);
        dzdx = dzdx + h * diff_basis_wx(0, df, 0);
        dzdy = dzdy + h * diff_basis_wx(1, df, 0);
        dz = dz + h * diff_basis_wx(2, df, 0);
      }
      wind_v(0, k) = wind_v(0, k) + (u_av[0][k] * dzdx + u_av[1][k] * dzdy - theta_metrics(0, k)) / dz;
    }
  }
};

}  // namespace gungho_model::ffsl_k
