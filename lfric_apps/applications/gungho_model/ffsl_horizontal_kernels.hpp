// Kernels of LFRic's semi-Lagrangian transport in advective form (horizontal
// part), the viscosity of mixing_alg and the consistent vertical wind: each a
// functor carrying the Fortran kernel's metadata, with an operator() for one
// column, run by psy::invoke. See ffsl.cpp for the algorithms that call
// them, ffsl_kernels.hpp for the FFSL kernels.
#pragma once

#include <Kokkos_Core.hpp>

#include "applications/gungho_model/ffsl.hpp"
#include "applications/gungho_model/ffsl_kernels.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::ffsl_k {

using psy::CROSS;
using psy::CROSS2D;
using psy::GH_DIFF_BASIS;
using psy::STENCIL;

// Port of crosses_rotated_panel_edge. `direction` is W (x) or S (y).
LFRIC_KERNEL bool crosses_rotated_panel_edge(const int edge_dist_left, const int edge_dist_right,
                                                       const int extent_size, const int panel_id,
                                                       const int direction) {
  bool consider_left = edge_dist_left > 0 && edge_dist_left < extent_size + 1;
  bool consider_right = edge_dist_right > 0 && edge_dist_right < extent_size + 1;
  consider_left = consider_left && psy::abs(rotated_panel_neighbour(panel_id, direction)) > 0;
  consider_right = consider_right && psy::abs(rotated_panel_neighbour(panel_id, direction + 2)) > 0;
  return consider_left || consider_right;
}

// panel_edge_dist_kernel: the number of cells from a cell to the nearest panel edge along each branch of the stencil
// (the first cell of the branch on the panel the branch ends on), or -FAR_AWAY if the branch stays on the panel.
struct panel_edge_dist_kernel {
  static constexpr const char* name = "panel_edge_dist";
  static constexpr auto meta_args =
      psy::args(field_vector<4>(GH_INTEGER, GH_WRITE, W3),                                 // panel_edge_dist W, E, S, N
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3), STENCIL(CROSS2D)));    // panel_id
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out_vector<4, int>& panel_edge_dist,
                               const psy::in_stencil2d<>& panel_id) const {
    const int ipanel = static_cast<int>(panel_id(0, 0, 0, 0));
    // The fields are held W, E, S, N; the stencil's branches are W, S, E, N.
    const int branch_of[4] = {face_W, face_E, face_S, face_N};
    for (int d = 0; d < 4; ++d) {
      const int branch = branch_of[d];
      const int n = panel_id.size(branch);
      const int ipanel_end = static_cast<int>(panel_id(branch, n - 1, 0, 0));
      panel_edge_dist(d, 0, 0) = -FAR_AWAY;
      if (ipanel != ipanel_end) {
        for (int j = 2; j <= n; ++j)
          if (static_cast<int>(panel_id(branch, j - 1, 0, 0)) == ipanel_end) {
            panel_edge_dist(d, 0, 0) = j - 1;
            break;
          }
      }
    }
  }
};

// face_selector_kernel / face_selector_halo_kernel (sci_face_selector_kernel_mod, sci_face_selector_halo_kernel_mod,
// both calling compute_face_selector): the first cell to reach a face computes it. The result depends on the order
// the cells are visited in (a face counted by one cell is not counted again by the next), so the Fortran PSy loop is
// a plain serial `do cell`; `sequential` makes psy::invoke run the loop so, in cell order on the host, on every
// backend.
LFRIC_KERNEL void compute_face_selector(const psy::out<int>& face_selector_ew, const psy::out<int>& face_selector_ns,
                                        const psy::out<int>& face_counter) {
  const int w_val = face_counter(face_W, 0), s_val = face_counter(face_S, 0), e_val = face_counter(face_E, 0),
            n_val = face_counter(face_N, 0);
  if (face_selector_ew(0, 0) == 0) {
    if (w_val == 0 && e_val == 0) {
      face_selector_ew(0, 0) = 2;
      face_counter(face_W, 0) = 1;
      face_counter(face_E, 0) = 1;
    } else if (w_val == 0 && e_val == 1) {
      face_selector_ew(0, 0) = 1;
      face_counter(face_W, 0) = 1;
    } else if (w_val == 1 && e_val == 0) {
      face_selector_ew(0, 0) = -1;
      face_counter(face_E, 0) = 1;
    }
  }
  if (face_selector_ns(0, 0) == 0) {
    if (s_val == 0 && n_val == 0) {
      face_selector_ns(0, 0) = 2;
      face_counter(face_S, 0) = 1;
      face_counter(face_N, 0) = 1;
    } else if (s_val == 0 && n_val == 1) {
      face_selector_ns(0, 0) = 1;
      face_counter(face_S, 0) = 1;
    } else if (s_val == 1 && n_val == 0) {
      face_selector_ns(0, 0) = -1;
      face_counter(face_N, 0) = 1;
    }
  }
}

struct face_selector_kernel {
  static constexpr const char* name = "face_selector";
  static constexpr auto meta_args = psy::args(field(GH_INTEGER, GH_WRITE, W3),    // face_selector_ew
                                              field(GH_INTEGER, GH_WRITE, W3),    // face_selector_ns
                                              field(GH_INTEGER, GH_WRITE, W2H));  // face_counter
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr bool sequential = true;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<int>& ew, const psy::out<int>& ns,
                               const psy::out<int>& counter) const {
    compute_face_selector(ew, ns, counter);
  }
};

struct face_selector_halo_kernel {
  static constexpr const char* name = "face_selector_halo";
  static constexpr auto meta_args = psy::args(field(GH_INTEGER, GH_WRITE, W3),    // face_selector_ew
                                              field(GH_INTEGER, GH_WRITE, W3),    // face_selector_ns
                                              field(GH_INTEGER, GH_WRITE, W2H));  // face_counter
  static constexpr auto operates_on = psy::HALO_CELL_COLUMN;
  static constexpr bool sequential = true;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::out<int>& ew, const psy::out<int>& ns,
                               const psy::out<int>& counter) const {
    compute_face_selector(ew, ns, counter);
  }
};

// int_setval_c over the owned and annexed dofs only (the generated PSy of compute_face_selectors; the port's
// builtin computes into the depth-1 halo as the apps' PSyclone script does for other invokes).
struct int_setval_c_annexed_kernel {
  static constexpr const char* name = "int_setval_c";
  static constexpr auto meta_args = psy::args(psy::field(GH_INTEGER, GH_WRITE, psy::ANY_SPACE(1)),
                                              psy::scalar(GH_INTEGER, GH_READ));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(int& x, const int c) const { x = c; }
};

// ============================================================================
// Horizontal semi-Lagrangian transport (the 1D parts of the kernels)
// ============================================================================

inline constexpr int hsl_maxl = 256;  // points in a column
inline constexpr int hsl_maxs = 33;  // cells in a one-dimensional stencil

using Data = lfric::View<r_def*>;
using ConstData = lfric::View<const r_def*>;

// The displacement of each point of a column along one axis, from the W2H
// departure distances of the cell's two faces along it.
LFRIC_KERNEL void hsl_displacement(r_def* disp, const psy::in<>& dep, const int dl, const int dr,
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
LFRIC_KERNEL void hsl_linear_1d(const Data& out, const ConstData& field, const int base, const int* smap,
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
LFRIC_KERNEL void hsl_cubic_1d(const Data& increment, const ConstData& field, const ConstData& field_swapped,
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
LFRIC_KERNEL void hsl_stencil_1d(int* map, const psy::in_stencil2d<>& f, const int me, const int left,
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

// horizontal_cubic_sl_kernel: both directions' cubic interpolations on a planar mesh (W3 or Wtheta).
struct horizontal_cubic_sl_kernel {
  static constexpr const char* name = "horizontal_cubic_sl";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(9)),                    // increment_x
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(9)),                    // increment_y
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS2D)),   // field_x
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS2D)),   // field_y
      field(GH_REAL, GH_READ, W2H),                                            // dep_pts
      scalar(GH_INTEGER, GH_READ));                                            // monotone
  static constexpr auto operates_on = CELL_COLUMN;
  int me;  // the stencil extent the algorithm gave field_x and field_y
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& increment_x, const psy::out<>& increment_y,
                               const psy::in_stencil2d<>& field_x, const psy::in_stencil2d<>& field_y,
                               const psy::in<>& dep_pts, const int monotone) const {
    const int nlayers = col.nlayers;
    const int nl = nlayers + increment_x.ndf() - 1;
    const bool wtheta = increment_x.ndf() == 2;
    int mx[hsl_maxs], my[hsl_maxs];
    int xl, xr, yl, yr;
    hsl_stencil_1d(mx, field_x, me, face_W, face_E, xl, xr);
    hsl_stencil_1d(my, field_y, me, face_S, face_N, yl, yr);
    const int base = increment_x.index(0);
    r_def disp[hsl_maxl];
    hsl_displacement(disp, dep_pts, face_W, face_E, nl, nlayers, wtheta, 1.0);
    hsl_cubic_1d(increment_x.data, field_y.data, field_y.data, false, 0, 0, base, mx, me, xl, xr, disp, nl, monotone);
    hsl_displacement(disp, dep_pts, face_S, face_N, nl, nlayers, wtheta, -1.0);
    hsl_cubic_1d(increment_y.data, field_x.data, field_x.data, false, 0, 0, base, my, me, yl, yr, disp, nl, monotone);
  }
};

// The displacement of the W2H dof df (W, S, E, N) of a column along x (xdir) or y, from the departure distances
// of the cell's faces and those of the neighbour across (the dep_pts stencil): horizontal_*_sl_w2h_1d.
LFRIC_KERNEL void hsl_w2h_displacement(r_def* disp, const psy::in_stencil2d<>& dep, const bool xdir, const int df,
                                       const int nl) {
  int l, r, lm1, rm1, lp1, rp1;
  r_def direction;
  if (xdir) {
    l = dep.index(face_W, 0, face_W);
    r = dep.index(face_W, 0, face_E);
    lm1 = dep.size(face_S) > 1 ? dep.index(face_S, 1, face_W) : l;
    rm1 = dep.size(face_S) > 1 ? dep.index(face_S, 1, face_E) : r;
    lp1 = dep.size(face_N) > 1 ? dep.index(face_N, 1, face_W) : l;
    rp1 = dep.size(face_N) > 1 ? dep.index(face_N, 1, face_E) : r;
    direction = 1.0;
  } else {
    l = dep.index(face_W, 0, face_S);
    r = dep.index(face_W, 0, face_N);
    lm1 = dep.size(face_W) > 1 ? dep.index(face_W, 1, face_S) : l;
    rm1 = dep.size(face_W) > 1 ? dep.index(face_W, 1, face_N) : r;
    lp1 = dep.size(face_E) > 1 ? dep.index(face_E, 1, face_S) : l;
    rp1 = dep.size(face_E) > 1 ? dep.index(face_E, 1, face_N) : r;
    direction = -1.0;
  }
  const auto& d = dep.data;
  // the dof's own face along the direction; the other two average the four faces across (behind or ahead)
  const bool own_l = xdir ? df == face_W : df == face_S, own_r = xdir ? df == face_E : df == face_N;
  const bool behind = xdir ? df == face_S : df == face_W;
  for (int k = 0; k < nl; ++k) {
    if (own_l) disp[k] = direction * d(l + k);
    else if (own_r) disp[k] = direction * d(r + k);
    else if (behind) disp[k] = 0.25 * direction * (((d(l + k) + d(r + k)) + d(lm1 + k)) + d(rm1 + k));
    else disp[k] = 0.25 * direction * (((d(l + k) + d(r + k)) + d(lp1 + k)) + d(rp1 + k));
  }
}

// The one-dimensional stencil of dof df of a W2H field along x or y (hsl_stencil_1d for one dof).
LFRIC_KERNEL void hsl_w2h_stencil_1d(int* map, const psy::in_stencil2d<>& f, const int me, const int left,
                                     const int right, const int df, int& extent_l, int& extent_r) {
  extent_l = f.size(left) - 1;
  extent_r = f.size(right) - 1;
  for (int i = -extent_l; i <= 0; ++i) map[i + me] = f.index(left, -i, df);
  for (int i = 1; i <= extent_r; ++i) map[i + me] = f.index(right, i, df);
}

// horizontal_linear_sl_w2h_kernel: both directions' linear interpolations of a W2H field.
struct horizontal_linear_sl_w2h_kernel {
  static constexpr const char* name = "horizontal_linear_sl_w2h";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, W2H),                    // field_out_x
      field(GH_REAL, GH_WRITE, W2H),                    // field_out_y
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS2D)),   // field
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS2D)));  // dep_pts
  static constexpr auto operates_on = CELL_COLUMN;
  int me;  // the stencil extent the algorithm gave field
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field_out_x, const psy::out<>& field_out_y,
                               const psy::in_stencil2d<>& field, const psy::in_stencil2d<>& dep_pts) const {
    const int nl = col.nlayers;
    int m[hsl_maxs];
    int el, er;
    r_def disp[hsl_maxl];
    for (int df = 0; df < 4; ++df) {
      hsl_w2h_stencil_1d(m, field, me, face_W, face_E, df, el, er);
      hsl_w2h_displacement(disp, dep_pts, true, df, nl);
      hsl_linear_1d(field_out_x.data, field.data, field_out_x.index(df), m, me, el, er, disp, nl);
    }
    for (int df = 0; df < 4; ++df) {
      hsl_w2h_stencil_1d(m, field, me, face_S, face_N, df, el, er);
      hsl_w2h_displacement(disp, dep_pts, false, df, nl);
      hsl_linear_1d(field_out_y.data, field.data, field_out_y.index(df), m, me, el, er, disp, nl);
    }
  }
};

// horizontal_cubic_sl_w2h_kernel: both directions' cubic interpolations of a W2H field (planar mesh).
struct horizontal_cubic_sl_w2h_kernel {
  static constexpr const char* name = "horizontal_cubic_sl_w2h";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, W2H),                    // increment_x
      field(GH_REAL, GH_WRITE, W2H),                    // increment_y
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS2D)),   // field_x
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS2D)),   // field_y
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS2D)),   // dep_pts
      scalar(GH_INTEGER, GH_READ));                     // monotone
  static constexpr auto operates_on = CELL_COLUMN;
  int me;  // the stencil extent the algorithm gave field_x and field_y
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& increment_x, const psy::out<>& increment_y,
                               const psy::in_stencil2d<>& field_x, const psy::in_stencil2d<>& field_y,
                               const psy::in_stencil2d<>& dep_pts, const int monotone) const {
    const int nl = col.nlayers;
    int m[hsl_maxs];
    int el, er;
    r_def disp[hsl_maxl];
    for (int df = 0; df < 4; ++df) {
      hsl_w2h_stencil_1d(m, field_y, me, face_W, face_E, df, el, er);
      hsl_w2h_displacement(disp, dep_pts, true, df, nl);
      hsl_cubic_1d(increment_x.data, field_y.data, field_y.data, false, 0, 0, increment_x.index(df), m, me, el, er,
                   disp, nl, monotone);
    }
    for (int df = 0; df < 4; ++df) {
      hsl_w2h_stencil_1d(m, field_x, me, face_S, face_N, df, el, er);
      hsl_w2h_displacement(disp, dep_pts, false, df, nl);
      hsl_cubic_1d(increment_y.data, field_x.data, field_x.data, false, 0, 0, increment_y.index(df), m, me, el, er,
                   disp, nl, monotone);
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
  static constexpr int max_layers = lfric::max_column_layers;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return lfric::column_array_bytes<r_def>(2 * levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& wind_v, const psy::in<>& wind,
                               const psy::in<>& theta_metrics, const psy::in<>& height, const psy::Basis& basis_w2,
                               const psy::Basis& diff_basis_wx) const {
    const int nlayers = col.nlayers;
    const int ndf_wx = height.ndf();
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY2(r_def, u_av, 2, column_levels);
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

// ============================================================================
// Horizontal FFSL departure distances (hori_dep_dist_ffsl_sphere_kernel_mod)
// ============================================================================

inline constexpr int ffsl_xy_maxl = lfric::max_column_layers;                 // layers of a column
inline constexpr int ffsl_xy_me = (hsl_maxs - 1) / 2;    // the centre of a one-dimensional stencil map

// One direction of hori_dep_dist_ffsl_sphere_code (or, with `spherical`
// false, hori_dep_dist_ffsl_1d). rel indices run -extent_l..extent_r;
// stencil_map[rel + max_extent] is the W3 dof of that column, at which the
// whole mass arrays are read (as the Fortran does with its stencil_map_1d).
LFRIC_KERNEL void hori_dep_dist_1d(
    const psy::Column& col, const bool x_direction, const bool spherical, const psy::out<>& dep_dist,
    const psy::out<>& frac_ref_flux, const psy::in<>& ref_flux, const psy::in_stencil2d<>& ref_mass,
    const psy::in_stencil2d<>& ref_mass_swapped, const int extent_l, const int extent_r, const int* stencil_map,
    const int max_extent, const psy::out<int>& dep_lowest_k, const psy::out<int>& dep_highest_k, const int ipanel,
    const int panel_edge_dist_l, const int panel_edge_dist_r, const int face_selector, const int ndep,
    const psy::inout<int>& error_flag, const bool cap_dep_points) {
  const int nlayers = col.nlayers;
  const int local_dofs[2] = {x_direction ? face_W : face_S, x_direction ? face_E : face_N};
  const r_def direction = x_direction ? 1.0 : -1.0;
  const int ndep_half = (ndep - 1) / 2;
  int rot_edge_dist_l = -FAR_AWAY, rot_edge_dist_r = FAR_AWAY;
  if (spherical) {
    if (psy::abs(rotated_panel_neighbour(ipanel, local_dofs[0])) > 0) rot_edge_dist_l = -psy::abs(panel_edge_dist_l);
    if (psy::abs(rotated_panel_neighbour(ipanel, local_dofs[1])) > 0) rot_edge_dist_r = psy::abs(panel_edge_dist_r);
  }
  const auto smap = [&](const int rel) { return stencil_map[rel + max_extent]; };
  LFRIC_COLUMN_SCRATCH(col);
  LFRIC_COLUMN_ARRAY(int, sign_flux, column_levels);
  LFRIC_COLUMN_ARRAY(int, sign_switch, column_levels);
  LFRIC_COLUMN_ARRAY(int, running_num_cells, column_levels);
  LFRIC_COLUMN_ARRAY(int, int_cell_switch, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, running_int_flux, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, swept_mass, column_levels);
  for (int df_idx = 1; df_idx <= psy::abs(face_selector); ++df_idx) {
    const int df = local_dofs[df_idx - psy::min(0, face_selector) - 1];
    const int dof_offset = (df == face_W || df == face_S) ? 0 : 1;
    const int w2h_idx = ref_flux.index(df);
    const int depk_idx = dep_lowest_k.index(df) + ndep_half;
    for (int k = 0; k < nlayers; ++k) {
      sign_flux[k] = static_cast<int>(psy::copysign(1.0, direction * ref_flux.data(w2h_idx + k)));
      running_num_cells[k] = 0;
      running_int_flux[k] = 0.0;
    }
    for (int stencil_sign = -1; stencil_sign <= 1; stencil_sign += 2) {
      const int sign_offset_k = (1 - stencil_sign) / 2;
      const int stencil_max_k =
          sign_offset_k * (extent_r + 1 - dof_offset) + (1 - sign_offset_k) * (extent_l + dof_offset);
      for (int k = 0; k < nlayers; ++k) swept_mass[k] = 0.0;
      int k_low = 0, k_high = nlayers - 1;
      for (int j = 1; j <= stencil_max_k; ++j) {
        const int rel_idx_k =
            psy::min(extent_r, psy::max(-extent_l, dof_offset - (j - 1) * stencil_sign + sign_offset_k - 1));
        const psy::in_stencil2d<>& mass =
            (rel_idx_k < rot_edge_dist_l + 1 || rel_idx_k > rot_edge_dist_r - 1) ? ref_mass_swapped : ref_mass;
        const int col_idx = smap(rel_idx_k);
        int any_int = 0;
        for (int k = k_low; k <= k_high; ++k) {
          sign_switch[k] = psy::abs((sign_flux[k] + stencil_sign) / 2);
          const int sgn = running_num_cells[k] + 2 - j >= 0 ? 1 : -1;
          const int fits = static_cast<int>(
              psy::copysign(1.0, psy::abs(ref_flux.data(w2h_idx + k)) - swept_mass[k] - mass.data(col_idx + k)));
          int_cell_switch[k] = sign_switch[k] * psy::abs((sgn + 1) / 2) * psy::abs((fits + 1) / 2);
        }
        for (int k = k_low; k <= k_high; ++k) {
          swept_mass[k] = swept_mass[k] + sign_switch[k] * mass.data(col_idx + k);
          running_int_flux[k] = running_int_flux[k] + int_cell_switch[k] * mass.data(col_idx + k);
          running_num_cells[k] = running_num_cells[k] + int_cell_switch[k];
          any_int = psy::max(any_int, int_cell_switch[k]);
        }
        const int depk_idx_l = depk_idx + rel_idx_k;
        if (any_int > 0) {
          const int k_low_prev = k_low, k_high_prev = k_high;
          for (int k = k_low_prev; k <= k_high_prev; ++k)
            if (int_cell_switch[k] == 1) {
              k_low = k;
              break;
            }
          for (int k = k_high_prev; k >= k_low_prev; --k)
            if (int_cell_switch[k] == 1) {
              k_high = k;
              break;
            }
          dep_lowest_k.data(depk_idx_l) = k_low;
          dep_highest_k.data(depk_idx_l) = k_high;
        } else {
          dep_lowest_k.data(depk_idx_l) = 0;
          dep_highest_k.data(depk_idx_l) = -1;
          break;
        }
      }
    }
    int min_rounding = 1;
    for (int k = 0; k < nlayers; ++k) {
      const r_def frac_flux_tmp = sign_flux[k] * (psy::abs(ref_flux.data(w2h_idx + k)) - running_int_flux[k]);
      const int sign_offset = (1 - sign_flux[k]) / 2;
      const int rel_idx = psy::min(
          extent_r, psy::max(-extent_l, dof_offset - running_num_cells[k] * sign_flux[k] + sign_offset - 1));
      const int stencil_max = sign_offset * (extent_r + 1 - dof_offset) + (1 - sign_offset) * (extent_l + dof_offset);
      const int sa = rel_idx - rot_edge_dist_l - 1 >= 0 ? 1 : -1, sb = rot_edge_dist_r - rel_idx - 1 >= 0 ? 1 : -1;
      const int swap_switch = 1 - (1 + sa) * (1 + sb) / 4;
      const int col_idx = smap(rel_idx);
      r_def frac_dep_dist = 0.0;
      if (running_num_cells[k] < stencil_max && swap_switch == 0)
        frac_dep_dist = frac_flux_tmp / ref_mass.data(col_idx + k);
      else if (running_num_cells[k] < stencil_max)
        frac_dep_dist = frac_flux_tmp / ref_mass_swapped.data(col_idx + k);
      else if (!cap_dep_points)
        // The departure point is beyond the stencil and is not to be capped: flag it for the algorithm.
        error_flag(0, 0) = error_flag(0, 0) + 1;
      dep_dist.data(w2h_idx + k) = direction * (static_cast<r_def>(sign_flux[k] * running_num_cells[k]) + frac_dep_dist);
      const int rounding_factor =
          1 + psy::abs(running_num_cells[k]) - psy::abs(static_cast<int>(dep_dist.data(w2h_idx + k)));
      min_rounding = psy::min(min_rounding, rounding_factor);
      frac_ref_flux.data(w2h_idx + k) = direction * rounding_factor * frac_flux_tmp;
      swept_mass[k] = static_cast<r_def>(rounding_factor);  // kept for the pass below
    }
    if (min_rounding == 0) {
      for (int k = 0; k < nlayers; ++k) {
        if (static_cast<int>(swept_mass[k]) != 0) continue;
        const int sign_offset = (1 - sign_flux[k]) / 2;
        const int rel_idx_k = psy::min(
            ndep_half, psy::max(-ndep_half, dof_offset - sign_flux[k] * (running_num_cells[k] + 1 - sign_offset)));
        const int depk_idx_l = depk_idx + rel_idx_k;
        if (k < dep_lowest_k.data(depk_idx_l)) dep_lowest_k.data(depk_idx_l) = k;
        if (k > dep_highest_k.data(depk_idx_l)) dep_highest_k.data(depk_idx_l) = k;
      }
    }
  }
}

// hori_dep_dist_ffsl_sphere_kernel: the horizontal departure distances of a cell's faces (those its face selectors
// give it), the fractional part of the reference flux, and for each face the range of layers in which each cell of
// the line is swept whole (dep_lowest_k, dep_highest_k: ndep values per face, the cell rel along at
// (ndep - 1) / 2 + rel). Near a rotated panel edge the mass beyond the edge is the other direction's.
struct hori_dep_dist_ffsl_sphere_kernel {
  static constexpr const char* name = "hori_dep_dist_ffsl_sphere";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),                    // dep_dist
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),                    // frac_ref_flux
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                     // ref_flux
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),                           // ref_mass_for_x
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),                           // ref_mass_for_y
      field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(4)),                 // dep_lowest_k
      field(GH_INTEGER, GH_WRITE, ANY_DISCONTINUOUS_SPACE(4)),                 // dep_highest_k
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),                     // panel_id
      field_vector<4>(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),        // panel_edge_dist W, E, S, N
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                  // face_selector_ew
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                  // face_selector_ns
      field(GH_INTEGER, GH_READWRITE, ANY_DISCONTINUOUS_SPACE(3)),             // error_flag
      scalar(GH_INTEGER, GH_READ),                                             // ndep
      scalar(GH_LOGICAL, GH_READ));                                            // cap_dep_points
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 4 * lfric::column_array_bytes<int>(levels) + 2 * lfric::column_array_bytes<r_def>(levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& dep_dist, const psy::out<>& frac_ref_flux,
                               const psy::in<>& ref_flux, const psy::in_stencil2d<>& ref_mass_for_x,
                               const psy::in_stencil2d<>& ref_mass_for_y, const psy::out<int>& dep_lowest_k,
                               const psy::out<int>& dep_highest_k, const psy::in<>& panel_id,
                               const psy::in_vector<4, int>& panel_edge_dist, const psy::in<int>& face_selector_ew,
                               const psy::in<int>& face_selector_ns, const psy::inout<int>& error_flag,
                               const int ndep, const bool cap_dep_points) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const int dist_W = panel_edge_dist(ped_W, 0, 0), dist_E = panel_edge_dist(ped_E, 0, 0),
              dist_S = panel_edge_dist(ped_S, 0, 0), dist_N = panel_edge_dist(ped_N, 0, 0);
    constexpr int me = ffsl_xy_me;
    int map_x[hsl_maxs], map_y[hsl_maxs];
    int xl, xr, yl, yr;
    hsl_stencil_1d(map_x, ref_mass_for_x, me, face_W, face_E, xl, xr);
    hsl_stencil_1d(map_y, ref_mass_for_y, me, face_S, face_N, yl, yr);
    const bool sph_x = crosses_rotated_panel_edge(dist_W, dist_E, psy::max(xl, xr), ipanel, face_W);
    hori_dep_dist_1d(col, true, sph_x, dep_dist, frac_ref_flux, ref_flux, ref_mass_for_x, ref_mass_for_y, xl, xr,
                     map_x, me, dep_lowest_k, dep_highest_k, ipanel, dist_W, dist_E, face_selector_ew(0, 0), ndep,
                     error_flag, cap_dep_points);
    const bool sph_y = crosses_rotated_panel_edge(dist_S, dist_N, psy::max(yl, yr), ipanel, face_S);
    hori_dep_dist_1d(col, false, sph_y, dep_dist, frac_ref_flux, ref_flux, ref_mass_for_y, ref_mass_for_x, yl, yr,
                     map_y, me, dep_lowest_k, dep_highest_k, ipanel, dist_S, dist_N, face_selector_ns(0, 0), ndep,
                     error_flag, cap_dep_points);
  }
};

// ============================================================================
// Horizontal FFSL flux with special panel-edge treatment (ffsl_flux_xy_special_edge_kernel_mod, ffsl_flux_xy_1d),
// for order 1 (Nirvana)
// ============================================================================

// Port of crosses_panel_edge with only_rotated = false. `direction` is the
// axis (1 x, 2 y); dof_L, dof_R are the cell's two faces along it.
LFRIC_KERNEL bool crosses_panel_edge(const int edge_dist_left, const int edge_dist_right,
                                               const int extent_size, const int order, const int num_faces_to_check,
                                               const int dof_L, const int dof_R, const psy::in<int>& dep_highest_k,
                                               const int ndep, const int depk_base_L, const int depk_base_R) {
  bool cross = false;
  const bool consider_left = edge_dist_left > 0 && edge_dist_left < extent_size + 1;
  const bool consider_right = edge_dist_right > 0 && edge_dist_right < extent_size + 1;
  (void)dof_L;
  (void)dof_R;
  if (consider_left || consider_right) {
    int closest_edge;
    if (consider_left && consider_right)
      closest_edge = psy::min(psy::abs(edge_dist_left), psy::abs(edge_dist_right));
    else if (consider_left)
      closest_edge = edge_dist_left;
    else
      closest_edge = edge_dist_right;
    if (closest_edge < order + 2) {
      cross = true;
    } else {
      if (consider_left) {
        const int max_int_dep_dist = -edge_dist_left + order + 1;
        if (dep_highest_k.data(depk_base_L + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
        if (!cross && num_faces_to_check == 2)
          if (dep_highest_k.data(depk_base_R + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
      }
      if (!cross && consider_right) {
        const int max_int_dep_dist = edge_dist_right - order - 1;
        if (dep_highest_k.data(depk_base_L + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
        if (!cross && num_faces_to_check == 2)
          if (dep_highest_k.data(depk_base_R + (ndep - 1) / 2 + max_int_dep_dist) > -1) cross = true;
      }
    }
  }
  return cross;
}

// Arguments of one direction of the horizontal flux kernel. The fields read through stencils are read as whole
// arrays at the columns of stencil_map (the Fortran's stencil_map_1d and stencil_map_pid).
struct Flux1dArgs {
  int nlayers;
  bool x_direction;
  const psy::out<>& flux;
  const psy::in_stencil2d<>& field;
  const psy::in_stencil2d<>& field_swapped;
  const psy::in_stencil2d<>& mass;
  const psy::in_stencil2d<>& mass_swapped;
  const psy::in<>& dep_dist;
  const psy::in<>& frac_dry_flux;
  const psy::in<int>& dep_lowest_k;
  const psy::in<int>& dep_highest_k;
  int extent_l, extent_r, max_extent;
  const int* stencil_map;      // [rel + max_extent]: W3 dof
  const int* stencil_map_pid;  // [rel + max_extent]: 2D W3 dof (panel_edge_dist)
  int ipanel, face_selector, ndep, monotone, edge_monotone;
  r_def min_val, dt;
  int pid_idx;
};

// Ports of ffsl_flux_xy_special_edge_1d (special = true) and ffsl_flux_xy_1d
// (special = false) for order 1. With special edges the reconstruction uses
// five cells (high_order_edges) and nirvana_special_edge near panel edges.
template <class EdgeDist>
LFRIC_KERNEL void ffsl_flux_xy_1d([[maybe_unused]] const psy::Column& col, const Flux1dArgs& a, const bool special, const EdgeDist& ped_l,
                                            const EdgeDist& ped_r, const EdgeDist& ped_sw_l,
                                            const EdgeDist& ped_sw_r) {
  constexpr int maxs = hsl_maxs;
  const int order = 1;
  const int order_offset = special ? 1 : 0;
  const int recon_size = special ? 3 + 2 * order : 1 + 2 * order;
  const int nlayers = a.nlayers;
  const r_def inv_dt = 1.0 / a.dt;
  const int local_dofs[2] = {a.x_direction ? face_W : face_S, a.x_direction ? face_E : face_N};
  const r_def direction = a.x_direction ? 1.0 : -1.0;
  const int ndep_half = (a.ndep - 1) / 2;
  const int rel_idx_min = psy::max(-a.extent_l, -ndep_half), rel_idx_max = psy::min(a.extent_r, ndep_half);
  const auto smap = [&](const int rel) { return a.stencil_map[rel + a.max_extent]; };
  int rot_edge_dist_l = -FAR_AWAY, rot_edge_dist_r = FAR_AWAY;
  int edge_dist_local[maxs];
  if (special) {
    const int rotated_l = rotated_panel_neighbour(a.ipanel, local_dofs[0]);
    const int rotated_r = rotated_panel_neighbour(a.ipanel, local_dofs[1]);
    if (psy::abs(rotated_l) > 0) rot_edge_dist_l = -psy::abs(ped_l(a.pid_idx));
    if (psy::abs(rotated_r) > 0) rot_edge_dist_r = psy::abs(ped_r(a.pid_idx));
    const auto nearest = [&](const int pid, const int rotated, const bool beyond) {
      int l, r;
      if (rotated == 1 && beyond) {
        l = -psy::abs(ped_sw_l(pid));
        r = psy::abs(ped_sw_r(pid));
      } else if (rotated == -1 && beyond) {
        l = -psy::abs(ped_sw_r(pid));
        r = psy::abs(ped_sw_l(pid));
      } else {
        l = -psy::abs(ped_l(pid));
        r = psy::abs(ped_r(pid));
      }
      return psy::abs(l) < psy::abs(r) ? l : r;
    };
    for (int rel = -a.extent_l; rel <= -1; ++rel)
      edge_dist_local[rel + a.max_extent] =
          nearest(a.stencil_map_pid[rel + a.max_extent], rotated_l, rel < rot_edge_dist_l + 1);
    edge_dist_local[a.max_extent] = nearest(a.pid_idx, 0, false);
    for (int rel = 1; rel <= a.extent_r; ++rel)
      edge_dist_local[rel + a.max_extent] =
          nearest(a.stencil_map_pid[rel + a.max_extent], rotated_r, rel > rot_edge_dist_r - 1);
    for (int rel = -a.extent_l; rel <= a.extent_r; ++rel)
      if (psy::abs(edge_dist_local[rel + a.max_extent]) > order) edge_dist_local[rel + a.max_extent] = 0;
  }
  LFRIC_COLUMN_SCRATCH(col);
  LFRIC_COLUMN_ARRAY(r_def, displacement, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, frac_dist, column_levels);
  LFRIC_COLUMN_ARRAY(r_def, flux_k, column_levels);
  LFRIC_COLUMN_ARRAY(int, sign_disp, column_levels);
  LFRIC_COLUMN_ARRAY(int, rel_dep_cell_idx, column_levels);
  LFRIC_COLUMN_ARRAY(int, mono_option, column_levels);
  LFRIC_COLUMN_ARRAY(int, spt_case, column_levels);
  LFRIC_COLUMN_ARRAY2(r_def, field_local, column_levels, 5);
  for (int df_idx = 1; df_idx <= psy::abs(a.face_selector); ++df_idx) {
    const int df = local_dofs[df_idx - psy::min(0, a.face_selector) - 1];
    const int w2h_idx = a.flux.index(df);
    const int idx_dep = a.dep_lowest_k.index(df) + ndep_half;
    const int dof_offset = (df == face_W || df == face_S) ? 0 : 1;
    for (int k = 0; k < nlayers; ++k) {
      displacement[k] = direction * a.dep_dist.data(w2h_idx + k);
      frac_dist[k] = psy::abs(displacement[k] - static_cast<r_def>(static_cast<int>(displacement[k])));
      sign_disp[k] = static_cast<int>(psy::copysign(1.0, displacement[k]));
      rel_dep_cell_idx[k] = dof_offset - static_cast<int>(displacement[k]) + (1 - sign_disp[k]) / 2 - 1;
      flux_k[k] = 0.0;
    }
    for (int rel = rel_idx_min; rel <= rel_idx_max; ++rel) {
      const int k_low = a.dep_lowest_k.data(idx_dep + rel), k_high = a.dep_highest_k.data(idx_dep + rel);
      const bool swapped = special && (rel < rot_edge_dist_l + 1 || rel > rot_edge_dist_r - 1);
      const psy::in_stencil2d<>& f = swapped ? a.field_swapped : a.field;
      const psy::in_stencil2d<>& m = swapped ? a.mass_swapped : a.mass;
      if (k_high > -1) {
        const int col_idx = smap(rel);
        for (int k = k_low; k <= k_high; ++k) {
          const int int_cell_idx = 1 + sign_disp[k] * (dof_offset - rel - 1 + (1 - sign_disp[k]) / 2);
          const int s1 = psy::abs(static_cast<int>(displacement[k])) - int_cell_idx >= 0 ? 1 : -1;
          const int s2 = int_cell_idx - 1 >= 0 ? 1 : -1;
          const int int_cell_switch = (1 + s1 * s2) / 2;
          flux_k[k] = flux_k[k] + int_cell_switch * f.data(col_idx + k) * m.data(col_idx + k);
        }
      }
    }
    bool monotone_same = true;
    for (int k = 0; k < nlayers; ++k) {
      if (special) {
        const int bounded = psy::min(a.extent_r, psy::max(-a.extent_l, rel_dep_cell_idx[k]));
        const int edge_dist = edge_dist_local[bounded + a.max_extent];
        spt_case[k] = (1 + sign_disp[k]) / 2 * (edge_dist + order + 1) + (1 - sign_disp[k]) / 2 * (order + 1 - edge_dist);
        mono_option[k] = spt_case[k] != order + 1 ? a.edge_monotone : a.monotone;
      } else {
        mono_option[k] = a.monotone;
      }
      if (k > 0 && mono_option[k] != mono_option[k - 1]) monotone_same = false;
    }
    (void)monotone_same;  // the per-layer and the column-wide forms give the same values
    for (int j = 1; j <= recon_size; ++j)
      for (int k = 0; k < nlayers; ++k) {
        const int rel = psy::min(a.extent_r, psy::max(-a.extent_l, rel_dep_cell_idx[k] + j - order - order_offset - 1));
        const int loc = (1 + sign_disp[k]) / 2 * j + (1 - sign_disp[k]) / 2 * (recon_size - j + 1);
        const int col_idx = smap(rel);
        if (special) {
          const int sa = rel - rot_edge_dist_l - 1 >= 0 ? 1 : -1, sb = rot_edge_dist_r - rel - 1 >= 0 ? 1 : -1;
          const r_def swap_switch = static_cast<r_def>(1 - (1 + sa) * (1 + sb) / 4);
          field_local[k][loc - 1] = (1.0 - swap_switch) * a.field.data(col_idx + k) + swap_switch * a.field_swapped.data(col_idx + k);
        } else {
          field_local[k][loc - 1] = a.field.data(col_idx + k);
        }
      }
    const r_def sixth = 1.0 / 6.0;
    for (int k = 0; k < nlayers; ++k) {
      const r_def* fl = field_local[k];
      r_def el, er, fc;
      r_def f3[3];
      if (special) {
        // nirvana_special_edge
        const r_def s1 = spt_case[k] == 1 ? 1.0 : 0.0, s2 = spt_case[k] == 2 ? 1.0 : 0.0,
                    s3 = spt_case[k] == 3 ? 1.0 : 0.0;
        el = sixth * (-s3 * fl[0] + (2.0 * s2 + 5.0 * s3) * fl[1] + (11.0 * s1 + 5.0 * s2 + 2.0 * s3) * fl[2] +
                      (-7.0 * s1 - s2) * fl[3] + 2.0 * s1 * fl[4]);
        er = sixth * (2.0 * s3 * fl[0] + (-s2 - 7.0 * s3) * fl[1] + (2.0 * s1 + 5.0 * s2 + 11.0 * s3) * fl[2] +
                      (5.0 * s1 + 2.0 * s2) * fl[3] - s1 * fl[4]);
        // monotonic_edge and the reconstruction with order 2: centred on fl[2]
        f3[0] = fl[1];
        f3[1] = fl[2];
        f3[2] = fl[3];
        fc = fl[2];
      } else {
        // nirvana_horizontal_edge
        el = (-fl[2] + 5.0 * fl[1] + 2.0 * fl[0]) * sixth;
        er = (-fl[0] + 5.0 * fl[1] + 2.0 * fl[2]) * sixth;
        f3[0] = fl[0];
        f3[1] = fl[1];
        f3[2] = fl[2];
        fc = fl[1];
      }
      monotonic_edge_1(f3, mono_option[k], a.min_val, el, er);
      const r_def recon = subgrid_quadratic_recon(frac_dist[k], fc, el, er, mono_option[k]);
      a.flux.data(w2h_idx + k) = inv_dt * (recon * a.frac_dry_flux.data(w2h_idx + k) + direction * sign_disp[k] * flux_k[k]);
    }
  }
}

// ffsl_flux_xy_special_edge_kernel: the horizontal mass flux through a cell's faces (those its face selectors give
// it): the whole cells swept through the face, from the precomputed layer ranges, plus the part of the departure
// cell from a subgrid reconstruction, which near a panel edge uses the shifted five-cell edge values and, beyond a
// rotated edge, the other direction's field and mass. The code is the order 1 form with high-order edges, the
// only one ported: the algorithm refuses any other, so `order` and `high_order_edges` arrive as 1 and true.
struct ffsl_flux_xy_special_edge_kernel {
  static constexpr const char* name = "ffsl_flux_xy_special_edge";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),                                    // flux
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),                                           // field_for_x
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),                                           // dry_mass_for_x
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),                                           // field_for_y
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS2D)),                                           // dry_mass_for_y
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                                     // dep_dist
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                                     // frac_dry_flux
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(4)),                                  // dep_lowest_k
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(4)),                                  // dep_highest_k
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),                                     // panel_id
      field_vector<2>(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),      // panel_edge_dist W, E
      field_vector<2>(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),      // panel_edge_dist S, N
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                                  // face_selector_ew
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                                  // face_selector_ns
      scalar(GH_LOGICAL, GH_READ),                                                             // high_order_edges
      scalar(GH_INTEGER, GH_READ),                                                             // order
      scalar(GH_INTEGER, GH_READ),                                                             // monotone
      scalar(GH_INTEGER, GH_READ),                                                             // edge_monotone
      scalar(GH_REAL, GH_READ),                                                                // min_val
      scalar(GH_INTEGER, GH_READ),                                                             // ndep
      scalar(GH_REAL, GH_READ));                                                               // dt
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 4 * lfric::column_array_bytes<int>(levels) + 3 * lfric::column_array_bytes<r_def>(levels) +
           lfric::column_array_bytes<r_def>(5 * levels);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& flux, const psy::in_stencil2d<>& field_for_x,
                               const psy::in_stencil2d<>& dry_mass_for_x, const psy::in_stencil2d<>& field_for_y,
                               const psy::in_stencil2d<>& dry_mass_for_y, const psy::in<>& dep_dist,
                               const psy::in<>& frac_dry_flux, const psy::in<int>& dep_lowest_k,
                               const psy::in<int>& dep_highest_k, const psy::in<>& panel_id,
                               const psy::in_stencil2d_vector<2, int>& panel_edge_dist_x,
                               const psy::in_stencil2d_vector<2, int>& panel_edge_dist_y,
                               const psy::in<int>& face_selector_ew, const psy::in<int>& face_selector_ns,
                               const bool high_order_edges, const int order, const int monotone,
                               const int edge_monotone, const r_def min_val, const int ndep, const r_def dt) const {
    (void)high_order_edges;
    constexpr int me = ffsl_xy_me;
    int map_x[hsl_maxs], map_y[hsl_maxs], pid_x[hsl_maxs], pid_y[hsl_maxs];
    int xl, xr, yl, yr;
    hsl_stencil_1d(map_x, field_for_x, me, face_W, face_E, xl, xr);
    hsl_stencil_1d(map_y, field_for_y, me, face_S, face_N, yl, yr);
    for (int i = -xl; i <= 0; ++i) pid_x[i + me] = panel_edge_dist_x.index(face_W, -i, 0);
    for (int i = 1; i <= xr; ++i) pid_x[i + me] = panel_edge_dist_x.index(face_E, i, 0);
    for (int i = -yl; i <= 0; ++i) pid_y[i + me] = panel_edge_dist_y.index(face_S, -i, 0);
    for (int i = 1; i <= yr; ++i) pid_y[i + me] = panel_edge_dist_y.index(face_N, i, 0);
    const int pidx = panel_id.index(0);
    const int ipanel = static_cast<int>(panel_id(0, 0));
    // The whole panel-edge distance arrays, read at the cells of the stencil.
    const auto& pW = panel_edge_dist_x.data[0];
    const auto& pE = panel_edge_dist_x.data[1];
    const auto& pS = panel_edge_dist_y.data[0];
    const auto& pN = panel_edge_dist_y.data[1];
    const int dW = pW(pidx), dE = pE(pidx), dS = pS(pidx), dN = pN(pidx);
    const int sel_ew = face_selector_ew(0, 0), sel_ns = face_selector_ns(0, 0);
    const Flux1dArgs a{col.nlayers, true,         flux,          field_for_x, field_for_y, dry_mass_for_x,
                       dry_mass_for_y, dep_dist,  frac_dry_flux, dep_lowest_k, dep_highest_k, xl,
                       xr,             me,        map_x,         pid_x,       ipanel,      sel_ew,
                       ndep,           monotone,  edge_monotone, min_val,     dt,          pidx};
    bool special = crosses_panel_edge(dW, dE, psy::max(xl, xr), order, sel_ew, face_W, face_E, dep_highest_k, ndep,
                                      dep_highest_k.index(face_W), dep_highest_k.index(face_E));
    ffsl_flux_xy_1d(col, a, special, pW, pE, pS, pN);
    const Flux1dArgs b{col.nlayers, false,        flux,          field_for_y, field_for_x, dry_mass_for_y,
                       dry_mass_for_x, dep_dist,  frac_dry_flux, dep_lowest_k, dep_highest_k, yl,
                       yr,             me,        map_y,         pid_y,       ipanel,      sel_ns,
                       ndep,           monotone,  edge_monotone, min_val,     dt,          pidx};
    special = crosses_panel_edge(dS, dN, psy::max(yl, yr), order, sel_ns, face_S, face_N, dep_highest_k, ndep,
                                 dep_highest_k.index(face_S), dep_highest_k.index(face_N));
    ffsl_flux_xy_1d(col, b, special, pS, pN, pE, pW);
  }
};

}  // namespace gungho_model::ffsl_k
