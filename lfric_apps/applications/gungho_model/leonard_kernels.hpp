// Kernels of the Leonard term (leonard_term_alg): the sub-filter fluxes of
// the resolved flow from the horizontal gradients of a field and of the
// vertical wind. Ports of leonard_term_kl_kernel_mod,
// leonard_term_th_kernel_mod and leonard_term_u_kernel_mod; see leonard.cpp
// for the algorithm.
#pragma once

#include <Kokkos_Core.hpp>

#include "applications/gungho_model/ffsl.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::leonard {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::CROSS;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_READWRITE;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::REGION;
using psy::STENCIL;
using psy::W1;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::scalar;

inline constexpr r_def EPS = 2.220446049250313e-16;  // epsilon(1.0_r_def)

// leonard_term_kl_kernel: the Leonard parameter capped by the vertical
// Courant number of the wind differences between neighbouring columns;
// zero at the surface and at the top of the boundary layer.
struct leonard_term_kl_kernel {
  static constexpr const char* name = "leonard_term_kl";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, W3),              // kl
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),  // velocity_w2v
                                              field(GH_REAL, GH_READ, Wtheta),               // height_wth
                                              scalar(GH_REAL, GH_READ),                      // dt
                                              scalar(GH_INTEGER, GH_READ));                  // bl_levels
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column&, const psy::inout<>& kl, const psy::in_stencil<>& w,
                               const psy::in<>& height_wth, const r_def& dt, const int& bl_levels) const {
    if (w.size() < 5) return;
    kl(0, 0) = 0.0;
    for (int k = 1; k <= bl_levels - 1; ++k) {
      const int kp = k + 1;
      r_def m = psy::abs(w(1, 0, kp) - w(0, 0, kp));
      m = psy::max(m, psy::abs(w(2, 0, kp) - w(0, 0, kp)));
      m = psy::max(m, psy::abs(w(3, 0, kp) - w(0, 0, kp)));
      m = psy::max(m, psy::abs(w(4, 0, kp) - w(0, 0, kp)));
      m = psy::max(m, psy::abs(w(1, 0, k) - w(0, 0, k)));
      m = psy::max(m, psy::abs(w(2, 0, k) - w(0, 0, k)));
      m = psy::max(m, psy::abs(w(3, 0, k) - w(0, 0, k)));
      m = psy::max(m, psy::abs(w(4, 0, k) - w(0, 0, k)));
      m = psy::max(m, r_def(EPS));
      kl(0, k) = psy::min(kl(0, k), 6.0 * (height_wth(0, kp) - height_wth(0, k)) / (dt * m));
    }
    kl(0, bl_levels) = 0.0;
  }
};

// leonard_term_th_kernel: the increment of a Wtheta field from the
// divergence of its Leonard flux over the boundary-layer levels.
struct leonard_term_th_kernel {
  static constexpr const char* name = "leonard_term_th";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),                 // field_inc
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),  // field
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS)),  // velocity_w2v
                                              field(GH_REAL, GH_READ, Wtheta),                  // dtrdz_tq_bl
                                              field(GH_REAL, GH_READ, W3),                      // kl
                                              field(GH_REAL, GH_READ, W3),                      // rho
                                              field(GH_REAL, GH_READ, W3),                      // height_w3
                                              scalar(GH_REAL, GH_READ),                         // planet_radius
                                              scalar(GH_INTEGER, GH_READ));                     // bl_levels
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 2 * lfric::column_array_bytes<r_def>(levels + 1);
  }
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field_inc, const psy::in_stencil<>& f,
                               const psy::in_stencil<>& w, const psy::in<>& dtrdz_tq_bl, const psy::in<>& kl,
                               const psy::in<>& rho, const psy::in<>& height_w3, const r_def& planet_radius,
                               const int& bl_levels) const {
    const int nlayers = col.nlayers;
    if (f.size() < 5) {
      for (int k = 0; k <= nlayers; ++k) field_inc(0, k) = 0.0;
      return;
    }
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, flux, column_levels + 1);
    LFRIC_COLUMN_ARRAY(r_def, rho_rsq, column_levels + 1);
    for (int k = 1; k <= bl_levels; ++k)
      rho_rsq[k] = rho(0, k) * (height_w3(0, k) + planet_radius) * (height_w3(0, k) + planet_radius);
    flux[0] = 0.0;
    field_inc(0, 0) = 0.0;
    for (int k = 1; k <= bl_levels - 1; ++k) {
      const int kp = k + 1;
      flux[k] = (kl(0, k) / 12.0) * (1.0 / 4.0) *
                ((f(0, 0, k) - f(1, 0, k)) * (w(0, 0, k) - w(1, 0, k)) +
                 (f(3, 0, k) - f(0, 0, k)) * (w(3, 0, k) - w(0, 0, k)) +
                 (f(0, 0, kp) - f(1, 0, kp)) * (w(0, 0, kp) - w(1, 0, kp)) +
                 (f(3, 0, kp) - f(0, 0, kp)) * (w(3, 0, kp) - w(0, 0, kp)) +
                 (f(0, 0, k) - f(2, 0, k)) * (w(0, 0, k) - w(2, 0, k)) +
                 (f(4, 0, k) - f(0, 0, k)) * (w(4, 0, k) - w(0, 0, k)) +
                 (f(0, 0, kp) - f(2, 0, kp)) * (w(0, 0, kp) - w(2, 0, kp)) +
                 (f(4, 0, kp) - f(0, 0, kp)) * (w(4, 0, kp) - w(0, 0, kp))) *
                rho_rsq[k];
    }
    flux[bl_levels] = 0.0;
    for (int k = 1; k <= bl_levels; ++k) field_inc(0, k) = -(flux[k] - flux[k - 1]) * dtrdz_tq_bl(0, k);
    for (int k = bl_levels + 1; k <= nlayers; ++k) field_inc(0, k) = 0.0;
  }
};

// leonard_term_u_kernel: the increment of the horizontal wind on the faces
// the cell computes (face selectors) from the divergence of its Leonard flux,
// over a region stencil that is rotated across cubed-sphere panel edges; the
// vertical wind's increment is copied from vel_w2v_inc.
struct leonard_term_u_kernel {
  static constexpr const char* name = "leonard_term_u";
  static constexpr auto meta_args =
      psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),                   // u_inc
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2), STENCIL(REGION)),  // u_n
                field(GH_REAL, GH_READ, Wtheta, STENCIL(REGION)),                      // velocity_w2v
                field(GH_REAL, GH_READ, Wtheta),                                       // vel_w2v_inc
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),                   // klm_sh_w2h
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                   // dtrdz_fd2
                field(GH_REAL, GH_READ, W1),                                           // height_w1
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                   // height_w2
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(2)),                   // wetrho_in_w2
                field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(REGION)),  // panel_id
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                // face_selector_ew
                field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),                // face_selector_ns
                scalar(GH_REAL, GH_READ),                                              // planet_radius
                scalar(GH_REAL, GH_READ),                                              // dt
                scalar(GH_INTEGER, GH_READ));                                          // bl_levels
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr std::size_t column_scratch_bytes(const int levels) {
    return 4 * lfric::column_array_bytes<r_def>(levels + 1);
  }
  LFRIC_KERNEL void operator()([[maybe_unused]] const psy::Column& col, const psy::out<>& u_inc, const psy::in_stencil<>& u_n,
                               const psy::in_stencil<>& velocity_w2v, const psy::in<>& vel_w2v_inc,
                               const psy::in<>& klm_sh_w2h, const psy::in<>& dtrdz_fd2, const psy::in<>& height_w1,
                               const psy::in<>& height_w2, const psy::in<>& wetrho_in_w2,
                               const psy::in_stencil<>& panel_id, const psy::in<int>& face_selector_ew,
                               const psy::in<int>& face_selector_ns, const r_def& planet_radius, const r_def& dt,
                               const int& bl_levels) const {
    const int ssize = u_n.size();
    if (ssize < 8) return;
    const auto& un = u_n.data;
    const auto& vw = velocity_w2v.data;
    const auto& pid = panel_id.data;
    // Fortran indices kept: dofs 1..6, stencil cells 1..9.
    int rot_w2[7][10], rot_dir[7][10], tw2[7][10], twt[10], vdir[7][10];
    for (int a = 0; a < 7; ++a)
      for (int b = 0; b < 10; ++b) rot_w2[a][b] = rot_dir[a][b] = tw2[a][b] = vdir[a][b] = 0;
    for (int b = 0; b < 10; ++b) twt[b] = 0;
    auto map_w2 = [&](const int df, const int s) { return u_n.index(s - 1, df - 1); };
    auto map_wt = [&](const int s) { return velocity_w2v.index(s - 1, 0); };
    auto pan = [&](const int s) { return static_cast<int>(pid(panel_id.index(s - 1, 0))); };
    const int cell_panel = pan(1);
    for (int sc = 1; sc <= ssize; ++sc) {
      const int panel_edge = 10 * cell_panel + pan(sc);
      switch (panel_edge) {
        case 41: case 32: case 16: case 25: case 64: case 53:
          rot_w2[1][sc] = map_w2(2, sc);
          rot_w2[2][sc] = map_w2(3, sc);
          rot_w2[3][sc] = map_w2(4, sc);
          rot_w2[4][sc] = map_w2(1, sc);
          rot_w2[5][sc] = map_w2(5, sc);
          rot_w2[6][sc] = map_w2(6, sc);
          rot_dir[1][sc] = -1; rot_dir[2][sc] = 1; rot_dir[3][sc] = -1; rot_dir[4][sc] = 1;
          break;
        case 14: case 23: case 61: case 52: case 46: case 35:
          rot_w2[1][sc] = map_w2(4, sc);
          rot_w2[2][sc] = map_w2(1, sc);
          rot_w2[3][sc] = map_w2(2, sc);
          rot_w2[4][sc] = map_w2(3, sc);
          rot_w2[5][sc] = map_w2(5, sc);
          rot_w2[6][sc] = map_w2(6, sc);
          rot_dir[1][sc] = 1; rot_dir[2][sc] = -1; rot_dir[3][sc] = 1; rot_dir[4][sc] = -1;
          break;
        default:
          for (int d = 1; d <= 6; ++d) {
            rot_w2[d][sc] = map_w2(d, sc);
            rot_dir[d][sc] = 1;
          }
          break;
      }
    }
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    LFRIC_COLUMN_SCRATCH(col);
    LFRIC_COLUMN_ARRAY(r_def, kl_fd1, column_levels + 1);
    LFRIC_COLUMN_ARRAY(r_def, flux, column_levels + 1);
    LFRIC_COLUMN_ARRAY(r_def, rho_rsq_fd1, column_levels + 1);
    LFRIC_COLUMN_ARRAY(r_def, dtrdzrho_fd2, column_levels + 1);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns) + 1;
      for (int s = 1; s <= ssize; ++s) {
        twt[s] = map_wt(s);
        for (int d = 1; d <= 6; ++d) {
          tw2[d][s] = rot_w2[d][s];
          vdir[d][s] = rot_dir[d][s];
        }
      }
      auto shift = [&](const int to_first, const int from_first, const int from_last) {
        // true_*(to_first:...) = rot_*(from_first:from_last), copying from the top down as Fortran's array copy
        const int n = from_last - from_first + 1;
        int tmp_wt[10], tmp_w2[7][10], tmp_dir[7][10];
        for (int i = 0; i < n; ++i) {
          tmp_wt[i] = map_wt(from_first + i);
          for (int d = 1; d <= 6; ++d) {
            tmp_w2[d][i] = rot_w2[d][from_first + i];
            tmp_dir[d][i] = rot_dir[d][from_first + i];
          }
        }
        for (int i = 0; i < n; ++i) {
          twt[to_first + i] = tmp_wt[i];
          for (int d = 1; d <= 6; ++d) {
            tw2[d][to_first + i] = tmp_w2[d][i];
            vdir[d][to_first + i] = tmp_dir[d][i];
          }
        }
      };
      if (ssize == 8) {
        // a cubed-sphere corner: the stencil has 8 cells, and the cell missing at the corner is filled in
        if (pan(2) != pan(3) && pan(6) == pan(7)) {
          if (df == 1 || df == 3) shift(4, 3, 8);
          else if (df == 2 || df == 4) shift(3, 2, 8);
        } else if (pan(4) != pan(5) && pan(2) == pan(8)) {
          if (df == 1 || df == 3) shift(5, 4, 8);
          else if (df == 2 || df == 4) shift(6, 5, 8);
        } else if (pan(6) != pan(7) && pan(3) == pan(4)) {
          if (df == 1 || df == 3) shift(8, 7, 8);
          else if (df == 2 || df == 4) shift(7, 6, 8);
        } else if (pan(2) != pan(8)) {
          if (df == 1 || df == 3) shift(9, 8, 8);
          else if (df == 2 || df == 4) shift(9, 2, 2);
        }
      }
      const int df2 = 2 * df;
      int df2m1 = df2 - 1, df2m2 = df2 - 2;
      const int df2p1 = df2 + 1;
      int df2p2 = df2 + 2, dfp2x2 = 2 * (df + 2);
      if (df2m1 < 2) df2m1 += 8;
      if (df2m2 < 2) df2m2 += 8;
      if (df2p2 > 9) df2p2 -= 8;
      if (dfp2x2 > 9) dfp2x2 -= 8;
      const int c = df - 1;  // the cell's own dof (0-based)
      for (int k = 1; k <= bl_levels; ++k) {
        r_def m = psy::abs(vw(twt[df2] + k) - vw(twt[1] + k));
        m = psy::max(m, psy::abs(vw(twt[1] + k) - vw(twt[df2m2] + k)));
        m = psy::max(m, psy::abs(vw(twt[df2] + k) - vw(twt[df2m1] + k)));
        m = psy::max(m, psy::abs(vw(twt[df2p2] + k) - vw(twt[1] + k)));
        m = psy::max(m, psy::abs(vw(twt[df2p1] + k) - vw(twt[df2] + k)));
        m = psy::max(m, r_def(EPS));
        kl_fd1[k] = psy::min(klm_sh_w2h(c, k), 6.0 * (height_w2(c, k) - height_w2(c, k - 1)) / (dt * m));
      }
      for (int k = 1; k <= bl_levels; ++k) {
        const int km = k - 1;
        const r_def weight_pl = (height_w1(c, k) - height_w2(c, km)) / (height_w2(c, k) - height_w2(c, km));
        const r_def weight_min = (height_w2(c, k) - height_w1(c, k)) / (height_w2(c, k) - height_w2(c, km));
        const r_def rho_fd1 = (weight_min * wetrho_in_w2(c, km)) + (weight_pl * wetrho_in_w2(c, k));
        rho_rsq_fd1[k] = rho_fd1 * (height_w1(c, k) + planet_radius) * (height_w1(c, k) + planet_radius);
      }
      for (int k = 0; k <= bl_levels - 1; ++k) dtrdzrho_fd2[k] = dtrdz_fd2(c, k) / wetrho_in_w2(c, k);
      flux[0] = 0.0;
      auto u = [&](const int s, const int k) { return un(tw2[df][s] + k); };
      auto vd = [&](const int s) { return static_cast<r_def>(vdir[df][s]); };
      auto v = [&](const int s, const int k) { return vw(twt[s] + k); };
      for (int k = 1; k <= bl_levels; ++k) {
        const int km = k - 1;
        flux[k] = (kl_fd1[k] / 12.0) * (1.0 / 8.0) *
                  (2.0 * ((vd(dfp2x2) * u(dfp2x2, km) - vd(df2) * u(df2, km)) +
                          (vd(dfp2x2) * u(dfp2x2, k) - vd(df2) * u(df2, k))) *
                       (v(1, k) - v(df2, k)) +
                   ((u(1, km) - vd(df2m2) * u(df2m2, km)) + (u(1, k) - vd(df2m2) * u(df2m2, k))) *
                       ((v(1, k) - v(df2m2, k)) + (v(df2, k) - v(df2m1, k))) +
                   ((vd(df2p2) * u(df2p2, km) - u(1, km)) + (vd(df2p2) * u(df2p2, k) - u(1, k))) *
                       ((v(df2p2, k) - v(1, k)) + (v(df2p1, k) - v(df2, k)))) *
                  rho_rsq_fd1[k];
      }
      for (int k = 0; k <= bl_levels - 1; ++k) u_inc(c, k) = -(flux[k + 1] - flux[k]) * dtrdzrho_fd2[k];
    }
    for (int k = 0; k <= bl_levels; ++k) u_inc(4, k) = vel_w2v_inc(0, k);
  }
};

}  // namespace gungho_model::leonard
