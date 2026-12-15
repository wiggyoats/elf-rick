// Kernels of LFRic's horizontal Smagorinsky mixing (smagorinsky_alg with
// conservative_diffusion) and the shear it reads: each a functor carrying the
// Fortran kernel's metadata, with an operator() for one column, run by
// psy::invoke. Ports of the kernels named in each comment; see smagorinsky.cpp
// for the algorithms that call them.
#pragma once

#include <Kokkos_Core.hpp>

#include "apps/gungho_model/ffsl.hpp"
#include "apps/gungho_model/physics.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::smag {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::CROSS;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_READWRITE;
using psy::GH_WRITE;
using psy::STENCIL;
using psy::W1;
using psy::W2;
using psy::W2H;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::scalar;

// LFRic's reference-element numbering, zero-based: faces W S E N B T and the
// W1 edges WB SB EB NB (bottom), SW SE NE NW (vertical).
enum { W = 0, S = 1, E = 2, N = 3, B = 4, T = 5 };
enum { WB = 0, SB = 1, EB = 2, NB = 3, SW = 4, SE = 5, NE = 6, NW = 7 };

inline constexpr r_def EPS = 2.220446049250313e-16;  // epsilon(1.0_r_def)
inline constexpr r_def LARGE_REAL_POSITIVE = 1.7976931348623157e308;

// calc_delta_at_wtheta_kernel: the smallest of a cell's horizontal widths at
// each Wtheta level (the bottom level the smaller of the two cells it
// touches; the surface LARGE).
struct calc_delta_at_wtheta_kernel {
  static constexpr const char* name = "calc_delta_at_wtheta";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta), field(GH_REAL, GH_READ, W2));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& delta,
                               const psy::in<>& dx_at_w2) const {
    delta(0, 0) = LARGE_REAL_POSITIVE;
    for (int k = 0; k < col.nlayers; ++k) {
      r_def mindx = LARGE_REAL_POSITIVE;
      for (int df = 0; df < 4; ++df) mindx = psy::min(mindx, dx_at_w2(df, k));
      delta(1, k) = mindx;
      delta(0, k) = psy::min(mindx, delta(0, k));
    }
  }
};

// cap_diffusion_coeff_kernel: visc = min(visc, cap).
struct cap_diffusion_coeff_kernel {
  static constexpr const char* name = "cap_diffusion_coeff";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta), field(GH_REAL, GH_READ, Wtheta));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& visc, const psy::in<>& cap) const {
    for (int k = 0; k <= col.nlayers; ++k) visc(0, k) = psy::min(visc(0, k), cap(0, k));
  }
};

// diffusion_flux_kernel: the diffusive flux of a tracer across the vertical
// faces of the (shifted) mesh.
struct diffusion_flux_kernel {
  static constexpr const char* name = "diffusion_flux";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2H),   // flux
                                              field(GH_REAL, GH_READ, W3),   // tracer
                                              field(GH_REAL, GH_READ, W2H),  // visc_h
                                              field(GH_REAL, GH_READ, W2H),  // rho_in_w2h
                                              field(GH_REAL, GH_READ, W2),   // dx_at_w2
                                              field(GH_REAL, GH_READ, W2),   // dA
                                              field(GH_REAL, GH_READ, W2H)); // rmultiplicity
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& flux, const psy::in<>& tracer,
                     const psy::in<>& visc_h, const psy::in<>& rho_in_w2h, const psy::in<>& dx_at_w2,
                     const psy::in<>& da, const psy::in<>& rmult) const {
    constexpr int grad_sign[4] = {1, -1, -1, 1};
    for (int df = 0; df < 4; ++df) {
      if (rmult(df, 1) < 1.0 - EPS) {
        for (int k = 1; k <= col.nlayers - 2; ++k)
          flux(df, k) = flux(df, k) + visc_h(df, k) * rho_in_w2h(df, k) * da(df, k) / dx_at_w2(df, k) *
                                          static_cast<r_def>(grad_sign[df]) * tracer(0, k);
      }
    }
  }
};

// fv_divergence_2d_kernel: the horizontal divergence of a W2H flux.
struct fv_divergence_2d_kernel {
  static constexpr const char* name = "fv_divergence_2d";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),   // difference
                                              field(GH_REAL, GH_READ, W2H),   // flux
                                              field(GH_REAL, GH_READ, W3));   // detj_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& difference, const psy::in<>& flux,
                               const psy::in<>& detj_w3) const {
    for (int k = 0; k < col.nlayers; ++k)
      difference(0, k) = (flux(E, k) - flux(W, k) + flux(S, k) - flux(N, k)) / detj_w3(0, k);
  }
};

// sample_wtheta_to_w3_kernel: the mean of the Wtheta values above and below.
struct sample_wtheta_to_w3_kernel {
  static constexpr const char* name = "sample_wtheta_to_w3";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3), field(GH_REAL, GH_READ, Wtheta));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& w3, const psy::in<>& wt) const {
    for (int k = 0; k < col.nlayers; ++k) w3(0, k) = 0.5 * (wt(0, k) + wt(1, k));
  }
};

// diffusion_momentum_flux_kernel: momentum fluxes at cell centres (W3),
// vertical edges (W1) and the shifted mesh's vertical faces. A vertical edge
// is filled by the first cell, in cell order, whose bottom value is still zero.
struct diffusion_momentum_flux_kernel {
  static constexpr const char* name = "diffusion_momentum_flux";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, W3),                                         // uflux_w3
      field(GH_REAL, GH_WRITE, W3),                                         // vflux_w3
      field(GH_REAL, GH_WRITE, W1),                                         // uflux_w1
      field(GH_REAL, GH_WRITE, W1),                                         // vflux_w1
      field(GH_REAL, GH_WRITE, ANY_SPACE(1)),                               // wflux_sh_w2h
      field(GH_REAL, GH_READ, W2, STENCIL(CROSS)),                          // u_physics
      field(GH_REAL, GH_READ, W2, STENCIL(CROSS)),                          // dx_at_w2
      field(GH_REAL, GH_READ, W2, STENCIL(CROSS)),                          // dA_at_w2
      field(GH_REAL, GH_READ, ANY_SPACE(2)),                                // dx_at_sh_w2
      field(GH_REAL, GH_READ, ANY_SPACE(2)),                                // dA_at_sh_w2
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS)),                         // visc_m_w2h
      field(GH_REAL, GH_READ, ANY_SPACE(1)),                                // visc_m_sh_w2h
      field(GH_REAL, GH_READ, W3),                                          // visc_m_w3
      field(GH_REAL, GH_READ, W3),                                          // rho_in_w3
      field(GH_REAL, GH_READ, ANY_SPACE(1)),                                // rho_in_sh_w2h
      field(GH_REAL, GH_READ, W2H, STENCIL(CROSS)),                         // rho_in_w2h
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS)),  // panel_id
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),               // face_selector_ew
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),               // face_selector_ns
      scalar(GH_LOGICAL, GH_READ));                                       // fullstress
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(
      const psy::Column& col, const psy::out<>& uflux_w3, const psy::out<>& vflux_w3, const psy::out<>& uflux_w1,
      const psy::out<>& vflux_w1, const psy::out<>& wflux_sh_w2h, const psy::in_stencil<>& u_physics,
      const psy::in_stencil<>& dx_at_w2, const psy::in_stencil<>& da_at_w2, const psy::in<>& dx_at_sh_w2,
      const psy::in<>& da_at_sh_w2, const psy::in_stencil<>& visc_m_w2h, const psy::in<>& visc_m_sh_w2h,
      const psy::in<>& visc_m_w3, const psy::in<>& rho_in_w3, const psy::in<>& rho_in_sh_w2h,
      const psy::in_stencil<>& rho_in_w2h, const psy::in_stencil<>& panel_id, const psy::in<int>& face_selector_ew,
      const psy::in<int>& face_selector_ns, const bool fullstress) const {
    // Neighbouring columns are reached through the stencil dofmaps, which
    // give each value's index; these are the fields' data.
    const int nlayers = col.nlayers;
    const auto &ufw3 = uflux_w3.data, &vfw3 = vflux_w3.data, &ufw1 = uflux_w1.data, &vfw1 = vflux_w1.data,
               &wfl = wflux_sh_w2h.data;
    const auto &up = u_physics.data, &dxd = dx_at_w2.data, &dad = da_at_w2.data, &dxs = dx_at_sh_w2.data,
               &das = da_at_sh_w2.data, &vmh = visc_m_w2h.data, &vms = visc_m_sh_w2h.data, &vm3 = visc_m_w3.data,
               &r3 = rho_in_w3.data, &rsh = rho_in_sh_w2h.data, &rh = rho_in_w2h.data, &pid = panel_id.data;
    if (u_physics.size() < 5) return;
    int tw2[6][5], tw2h[4][5], vec_dir[6][5];
    const int cell_panel = static_cast<int>(pid(panel_id.index(0, 0)));
    for (int sc = 0; sc < 5; ++sc) {
      const int stencil_panel = static_cast<int>(pid(panel_id.index(sc, 0)));
      // stencil_directions(2:5) = W, S, E, N
      const int rotation = cell_panel != stencil_panel ? rotated_panel_neighbour(cell_panel, sc - 1) : 0;
      if (rotation == 1) {
        tw2[W][sc] = u_physics.index(sc, S); tw2[S][sc] = u_physics.index(sc, E);
        tw2[E][sc] = u_physics.index(sc, N); tw2[N][sc] = u_physics.index(sc, W);
        tw2h[W][sc] = visc_m_w2h.index(sc, S); tw2h[S][sc] = visc_m_w2h.index(sc, E);
        tw2h[E][sc] = visc_m_w2h.index(sc, N); tw2h[N][sc] = visc_m_w2h.index(sc, W);
        vec_dir[W][sc] = -1; vec_dir[S][sc] = 1; vec_dir[E][sc] = -1; vec_dir[N][sc] = 1;
      } else if (rotation == -1) {
        tw2[W][sc] = u_physics.index(sc, N); tw2[S][sc] = u_physics.index(sc, W);
        tw2[E][sc] = u_physics.index(sc, S); tw2[N][sc] = u_physics.index(sc, E);
        tw2h[W][sc] = visc_m_w2h.index(sc, N); tw2h[S][sc] = visc_m_w2h.index(sc, W);
        tw2h[E][sc] = visc_m_w2h.index(sc, S); tw2h[N][sc] = visc_m_w2h.index(sc, E);
        vec_dir[W][sc] = 1; vec_dir[S][sc] = -1; vec_dir[E][sc] = 1; vec_dir[N][sc] = -1;
      } else {
        for (int df = 0; df < 4; ++df) {
          tw2[df][sc] = u_physics.index(sc, df);
          tw2h[df][sc] = visc_m_w2h.index(sc, df);
          vec_dir[df][sc] = 1;
        }
        vec_dir[B][sc] = 1;
        vec_dir[T][sc] = 1;
      }
      tw2[B][sc] = u_physics.index(sc, B);
      tw2[T][sc] = u_physics.index(sc, T);
    }
    const int c3 = uflux_w3.index(0);
    for (int k = 0; k < nlayers; ++k) {
      const int e = u_physics.index(0, E) + k, w = u_physics.index(0, W) + k, n = u_physics.index(0, N) + k,
                s = u_physics.index(0, S) + k;
      const r_def dudx_w3 = (up(e) - up(w)) * 2.0 / (dxd(e) + dxd(w));
      const r_def dax_at_w3 = 0.5 * (dad(e) + dad(w));
      ufw3(c3 + k) = -r3(c3 + k) * vm3(c3 + k) * dudx_w3 * dax_at_w3;
      r_def dvdy_w3 = (up(n) - up(s)) * 2.0 / (dxd(n) + dxd(s));
      dvdy_w3 = -1.0 * dvdy_w3;
      const r_def day_at_w3 = 0.5 * (dad(n) + dad(s));
      vfw3(c3 + k) = -r3(c3 + k) * vm3(c3 + k) * dvdy_w3 * day_at_w3;
    }
    if (fullstress)
      for (int k = 0; k < nlayers; ++k) {
        ufw3(c3 + k) = 2.0 * ufw3(c3 + k);
        vfw3(c3 + k) = 2.0 * vfw3(c3 + k);
      }
    constexpr int vertical_edges[4] = {SW, SE, NE, NW};
    for (int j = 0; j < 4; ++j) {
      const int df = vertical_edges[j];
      const int e1 = uflux_w1.index(df);
      if (ufw1(e1) != 0.0) continue;
      int gsx = 0, gsy = 0, st_xu = 0, st_yv = 0, df_xu = 0, df_yv = 0;
      switch (df) {
        case SW: gsx = -1; gsy = -1; st_xu = 2; st_yv = 1; df_xu = W; df_yv = S; break;
        case SE: gsx = 1; gsy = -1; st_xu = 2; st_yv = 3; df_xu = E; df_yv = S; break;
        case NE: gsx = 1; gsy = 1; st_xu = 4; st_yv = 3; df_xu = E; df_yv = N; break;
        default: gsx = -1; gsy = 1; st_xu = 4; st_yv = 1; df_xu = W; df_yv = N; break;  // NW
      }
      for (int k = 0; k < nlayers; ++k) {
        const r_def visc_m_w1 = 0.25 * (vmh(tw2h[df_xu][0] + k) + vmh(tw2h[df_yv][0] + k) +
                                        vmh(tw2h[df_xu][st_xu] + k) + vmh(tw2h[df_yv][st_yv] + k));
        const r_def rho_in_w1 = 0.25 * (rh(tw2h[df_xu][0] + k) + rh(tw2h[df_yv][0] + k) +
                                        rh(tw2h[df_xu][st_xu] + k) + rh(tw2h[df_yv][st_yv] + k));
        const r_def dy_at_w1 = 0.5 * (dxd(tw2[df_yv][0] + k) + dxd(tw2[df_yv][st_yv] + k));
        const r_def dudy_w1 = static_cast<r_def>(gsy) *
                              (static_cast<r_def>(vec_dir[df_xu][st_xu]) * up(tw2[df_xu][st_xu] + k) -
                               up(tw2[df_xu][0] + k)) /
                              dy_at_w1;
        ufw1(e1 + k) = -rho_in_w1 * visc_m_w1 * dudy_w1;
        const r_def dx_at_w1 = 0.5 * (dxd(tw2[df_xu][0] + k) + dxd(tw2[df_xu][st_xu] + k));
        r_def dvdx_w1 = static_cast<r_def>(gsx) *
                        (static_cast<r_def>(vec_dir[df_yv][st_yv]) * up(tw2[df_yv][st_yv] + k) -
                         up(tw2[df_yv][0] + k)) /
                        dx_at_w1;
        dvdx_w1 = -1.0 * dvdx_w1;
        vfw1(e1 + k) = -rho_in_w1 * visc_m_w1 * dvdx_w1;
      }
      if (fullstress)
        for (int k = 0; k < nlayers; ++k) {
          ufw1(e1 + k) = ufw1(e1 + k) + vfw1(e1 + k);
          vfw1(e1 + k) = ufw1(e1 + k);
        }
      for (int k = 0; k < nlayers; ++k) {
        const r_def day_at_w1 = 0.5 * (dad(tw2[df_yv][0] + k) + dad(tw2[df_yv][st_yv] + k));
        ufw1(e1 + k) = ufw1(e1 + k) * day_at_w1;
        const r_def dax_at_w1 = 0.5 * (dad(tw2[df_xu][0] + k) + dad(tw2[df_xu][st_xu] + k));
        vfw1(e1 + k) = vfw1(e1 + k) * dax_at_w1;
      }
    }
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      int sc = 0, grad_sign = 0, wind_sign = 0;
      switch (df) {
        case W: sc = 1; grad_sign = -1; wind_sign = 1; break;
        case S: sc = 2; grad_sign = -1; wind_sign = -1; break;
        case E: sc = 3; grad_sign = 1; wind_sign = 1; break;
        default: sc = 4; grad_sign = 1; wind_sign = -1; break;  // N
      }
      const int fh = wflux_sh_w2h.index(df), fw = dx_at_sh_w2.index(df);
      for (int k = 1; k <= nlayers - 1; ++k) {
        const r_def dwdx = static_cast<r_def>(grad_sign) * (up(tw2[B][sc] + k) - up(tw2[B][0] + k)) / dxs(fw + k);
        wfl(fh + k) = -rsh(fh + k) * vms(fh + k) * dwdx * das(fw + k);
      }
      if (fullstress)
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def dz = 0.5 * (dxd(tw2[B][sc] + k) + dxd(tw2[B][0] + k));
          r_def dudz = (up(u_physics.index(0, df) + k) - up(u_physics.index(0, df) + k - 1)) / dz;
          dudz = static_cast<r_def>(wind_sign) * dudz;
          wfl(fh + k) = wfl(fh + k) - rsh(fh + k) * vms(fh + k) * dudz * das(fw + k);
        }
    }
    if (fullstress) {
      for (int j = 0; j < 2; ++j) {
        const int df = j == 0 ? WB : EB;
        const int e1 = uflux_w1.index(df);
        if (ufw1(e1 + 1) != 0.0) continue;
        const int df_w2 = j == 0 ? W : E, sc = j == 0 ? 1 : 3, grad_sign = j == 0 ? -1 : 1;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def daz = 0.5 * (dad(tw2[B][0] + k) + dad(tw2[B][sc] + k));
          const r_def dwdx = static_cast<r_def>(grad_sign) * (up(tw2[B][sc] + k) - up(tw2[B][0] + k)) /
                             dxs(dx_at_sh_w2.index(df_w2) + k);
          ufw1(e1 + k) = -rsh(wflux_sh_w2h.index(df_w2) + k) * vms(wflux_sh_w2h.index(df_w2) + k) * dwdx * daz;
        }
      }
      for (int j = 0; j < 2; ++j) {
        const int df = j == 0 ? SB : NB;
        const int e1 = uflux_w1.index(df);
        if (vfw1(e1 + 1) != 0.0) continue;
        const int df_w2 = j == 0 ? S : N, sc = j == 0 ? 2 : 4, grad_sign = j == 0 ? -1 : 1;
        for (int k = 1; k <= nlayers - 1; ++k) {
          const r_def daz = 0.5 * (dad(tw2[B][0] + k) + dad(tw2[B][sc] + k));
          const r_def dwdy = static_cast<r_def>(grad_sign) * (up(tw2[B][sc] + k) - up(tw2[B][0] + k)) /
                             dxs(dx_at_sh_w2.index(df_w2) + k);
          vfw1(e1 + k) = -rsh(wflux_sh_w2h.index(df_w2) + k) * vms(wflux_sh_w2h.index(df_w2) + k) * dwdy * daz;
        }
      }
    }
  }
};

// divergence_momentum_flux_kernel: the divergence of the momentum fluxes at
// the cell's faces, over the face volume and density.
struct divergence_momentum_flux_kernel {
  static constexpr const char* name = "divergence_momentum_flux";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, W2),                                         // u_inc
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS)),                          // uflux_w3
      field(GH_REAL, GH_READ, W3, STENCIL(CROSS)),                          // vflux_w3
      field(GH_REAL, GH_READ, W1),                                          // uflux_w1
      field(GH_REAL, GH_READ, W1),                                          // vflux_w1
      field(GH_REAL, GH_READ, ANY_SPACE(1)),                                // wflux_sh_w2h
      field(GH_REAL, GH_READ, W2),                                          // detj_at_w2
      field(GH_REAL, GH_READ, Wtheta),                                      // rho_in_wth
      field(GH_REAL, GH_READ, W2H),                                         // rho_in_w2h
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS)),  // panel_id
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),               // face_selector_ew
      field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),               // face_selector_ns
      scalar(GH_LOGICAL, GH_READ));                                       // fullstress
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(
      const psy::Column& col, const psy::out<>& u_inc, const psy::in_stencil<>& uflux_w3,
      const psy::in_stencil<>& vflux_w3, const psy::in<>& uflux_w1, const psy::in<>& vflux_w1,
      const psy::in<>& wflux_sh_w2h, const psy::in<>& detj_at_w2, const psy::in<>& rho_in_wth,
      const psy::in<>& rho_in_w2h, const psy::in_stencil<>& panel_id, const psy::in<int>& face_selector_ew,
      const psy::in<int>& face_selector_ns, const bool fullstress) const {
    const int nlayers = col.nlayers;
    const auto& ui = u_inc.data;
    const auto &ufw3 = uflux_w3.data, &vfw3 = vflux_w3.data, &ufw1 = uflux_w1.data, &vfw1 = vflux_w1.data,
               &wfl = wflux_sh_w2h.data, &dj = detj_at_w2.data, &rwt = rho_in_wth.data, &rh = rho_in_w2h.data,
               &pid = panel_id.data;
    if (uflux_w3.size() < 5) return;
    const int cell_panel = static_cast<int>(pid(panel_id.index(0, 0)));
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    for (int j = 1; j <= psy::abs(ew) + psy::abs(ns); ++j) {
      const int df = face_from_face_selector(j, ew, ns);
      int p = 0, m = 0, b = 0, sc = 0, grad_sign = 0;
      switch (df) {
        case W: p = NW; m = SW; b = WB; sc = 1; grad_sign = -1; break;
        case S: p = SE; m = SW; b = SB; sc = 2; grad_sign = -1; break;
        case E: p = NE; m = SE; b = EB; sc = 3; grad_sign = 1; break;
        default: p = NE; m = NW; b = NB; sc = 4; grad_sign = 1; break;  // N
      }
      const int stencil_panel = static_cast<int>(pid(panel_id.index(sc, 0)));
      int rotation = 0, vec_dir_x = 0, vec_dir_y = 0;
      if (cell_panel != stencil_panel) {
        rotation = rotated_panel_neighbour(cell_panel, sc - 1);
        if (rotation == 1) { vec_dir_x = 1; vec_dir_y = -1; }
        if (rotation == -1) { vec_dir_x = -1; vec_dir_y = 1; }
      }
      const int f = u_inc.index(df), fh = rho_in_w2h.index(df);
      const int c0 = uflux_w3.index(0, 0), cs = uflux_w3.index(sc, 0);
      const int ep = uflux_w1.index(p), em = uflux_w1.index(m), eb = uflux_w1.index(b);
      if (df == W || df == E) {
        for (int k = 0; k < nlayers; ++k) {
          const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
          const r_def dflux = rotation != 0
                                  ? static_cast<r_def>(grad_sign) *
                                        (static_cast<r_def>(vec_dir_x) * vfw3(cs + k) - ufw3(c0 + k))
                                  : static_cast<r_def>(grad_sign) * (ufw3(cs + k) - ufw3(c0 + k));
          ui(f + k) = -dflux * r_volume;
        }
        for (int k = 0; k < nlayers; ++k) {
          const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
          const r_def dflux = ufw1(ep + k) - ufw1(em + k);
          ui(f + k) = ui(f + k) - dflux * r_volume;
        }
        if (fullstress)
          for (int k = 0; k < nlayers; ++k) {
            const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
            const r_def dflux = ufw1(eb + k + 1) - ufw1(eb + k);
            ui(f + k) = ui(f + k) - dflux * r_volume;
          }
      } else {
        for (int k = 0; k < nlayers; ++k) {
          const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
          const r_def dflux = rotation != 0
                                  ? static_cast<r_def>(grad_sign) *
                                        (static_cast<r_def>(vec_dir_y) * ufw3(cs + k) - vfw3(c0 + k))
                                  : static_cast<r_def>(grad_sign) * (vfw3(cs + k) - vfw3(c0 + k));
          ui(f + k) = dflux * r_volume;
        }
        for (int k = 0; k < nlayers; ++k) {
          const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
          const r_def dflux = vfw1(ep + k) - vfw1(em + k);
          ui(f + k) = ui(f + k) + dflux * r_volume;
        }
        if (fullstress)
          for (int k = 0; k < nlayers; ++k) {
            const r_def r_volume = 1.0 / dj(f + k) / rh(fh + k);
            const r_def dflux = vfw1(eb + k + 1) - vfw1(eb + k);
            ui(f + k) = ui(f + k) + dflux * r_volume;
          }
      }
    }
    const int fb = u_inc.index(B);
    const int he = wflux_sh_w2h.index(E), hw = wflux_sh_w2h.index(W), hn = wflux_sh_w2h.index(N),
              hs = wflux_sh_w2h.index(S);
    for (int k = 1; k <= nlayers - 1; ++k) {
      const r_def dflux = (wfl(he + k) - wfl(hw + k) + wfl(hn + k) - wfl(hs + k));
      ui(fb + k) = -dflux / dj(fb + k) / rwt(rho_in_wth.index(0) + k);
    }
  }
};

// smagorinsky_shear_kernel: the magnitude of the resolved strain at Wtheta
// levels, sqrt(2 S_ij S_ij).
struct smagorinsky_shear_kernel {
  static constexpr const char* name = "smagorinsky_shear";
  static constexpr auto meta_args = psy::args(
      field(GH_REAL, GH_WRITE, Wtheta),                                      // shear
      field(GH_REAL, GH_READ, W2, STENCIL(CROSS)),                           // u_physics
      field(GH_REAL, GH_READ, W2),                                           // dx_at_w2
      field(GH_REAL, GH_READ, Wtheta),                                       // height_wth
      field(GH_REAL, GH_READ, W3),                                           // height_w3
      field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS)));  // panel_id
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& shear,
                               const psy::in_stencil<>& u_physics, const psy::in<>& dx_at_w2,
                               const psy::in<>& height_wth, const psy::in<>& height_w3,
                               const psy::in_stencil<>& panel_id) const {
    const int nlayers = col.nlayers;
    const auto& sh = shear.data;
    const auto &un = u_physics.data, &dxd = dx_at_w2.data, &hwt = height_wth.data, &hw3 = height_w3.data,
               &pid = panel_id.data;
    const int b = shear.index(0);
    if (u_physics.size() < 5) {
      for (int k = 0; k <= nlayers; ++k) sh(b + k) = 0.0;
      return;
    }
    int tsm[6][5], vec_dir[6][5];
    const int cell_panel = static_cast<int>(pid(panel_id.index(0, 0)));
    for (int sc = 0; sc < 5; ++sc) {
      const int stencil_panel = static_cast<int>(pid(panel_id.index(sc, 0)));
      const int panel_edge = 10 * cell_panel + stencil_panel;
      const bool first = panel_edge == 41 || panel_edge == 32 || panel_edge == 16 || panel_edge == 25 ||
                         panel_edge == 64 || panel_edge == 53;
      const bool second = panel_edge == 14 || panel_edge == 23 || panel_edge == 61 || panel_edge == 52 ||
                          panel_edge == 46 || panel_edge == 35;
      if (first) {
        tsm[0][sc] = u_physics.index(sc, 1); tsm[1][sc] = u_physics.index(sc, 2);
        tsm[2][sc] = u_physics.index(sc, 3); tsm[3][sc] = u_physics.index(sc, 0);
        vec_dir[0][sc] = -1; vec_dir[1][sc] = 1; vec_dir[2][sc] = -1; vec_dir[3][sc] = 1;
      } else if (second) {
        tsm[0][sc] = u_physics.index(sc, 3); tsm[1][sc] = u_physics.index(sc, 0);
        tsm[2][sc] = u_physics.index(sc, 1); tsm[3][sc] = u_physics.index(sc, 2);
        vec_dir[0][sc] = 1; vec_dir[1][sc] = -1; vec_dir[2][sc] = 1; vec_dir[3][sc] = -1;
      } else {
        for (int df = 0; df < 4; ++df) {
          tsm[df][sc] = u_physics.index(sc, df);
          vec_dir[df][sc] = 1;
        }
      }
      tsm[4][sc] = u_physics.index(sc, 4);
      tsm[5][sc] = u_physics.index(sc, 5);
      vec_dir[4][sc] = 1;
      vec_dir[5][sc] = 1;
    }
    const auto u = [&](const int df, const int sc, const int k) { return un(tsm[df][sc] + k); };
    const auto vd = [&](const int df, const int sc) { return static_cast<r_def>(vec_dir[df][sc]); };
    const auto idx_w2 = [&](const int k, const int df) { return 1.0 / dxd(u_physics.index(0, df) + k); };
    const auto idx2 = [&](const int k) {
      const r_def a = 2.0 / (dxd(u_physics.index(0, 0) + k) + dxd(u_physics.index(0, 2) + k));
      return a * a;
    };
    const auto idy2 = [&](const int k) {
      const r_def a = 2.0 / (dxd(u_physics.index(0, 1) + k) + dxd(u_physics.index(0, 3) + k));
      return a * a;
    };
    const auto dz_w3 = [&](const int k) { return hwt(b + k + 1) - hwt(b + k); };
    const auto idz_w3_2 = [&](const int k) {
      const r_def i = 1.0 / dz_w3(k);
      return i * i;
    };
    const int c3 = height_w3.index(0);
    const auto idz_wth = [&](const int k) { return 1.0 / (hw3(c3 + k) - hw3(c3 + k - 1)); };
    const auto sq = [](const r_def x) { return x * x; };
    // Fortran stencil cells 1..5 and dofs 1..6 are 0..4 and 0..5 here.
    const auto ssq12_at = [&](const int k) {
      return (sq(idx_w2(k, 1) * (u(0, 0, k) - vd(0, 2) * u(0, 2, k)) -
                 idx_w2(k, 0) * (u(1, 0, k) - vd(1, 1) * u(1, 1, k))) +
              sq(idx_w2(k, 1) * (u(2, 0, k) - vd(2, 2) * u(2, 2, k)) -
                 idx_w2(k, 2) * (vd(1, 3) * u(1, 3, k) - u(1, 0, k))) +
              sq(idx_w2(k, 3) * (vd(0, 4) * u(0, 4, k) - u(0, 0, k)) -
                 idx_w2(k, 0) * (u(3, 0, k) - vd(3, 1) * u(3, 1, k))) +
              sq(idx_w2(k, 3) * (vd(2, 4) * u(2, 4, k) - u(2, 0, k)) -
                 idx_w2(k, 2) * (vd(3, 3) * u(3, 3, k) - u(3, 0, k)))) /
             4.0;
    };
    r_def ssq12k = ssq12_at(0);
    sh(b) = 0.0;
    for (int k = 1; k <= nlayers - 1; ++k) {
      const int km = k - 1;
      const r_def wp_w3 = (hwt(b + k) - hw3(c3 + km)) / (hw3(c3 + k) - hw3(c3 + km));
      const r_def wm_w3 = (hw3(c3 + k) - hwt(b + k)) / (hw3(c3 + k) - hw3(c3 + km));
      const r_def wp_wth = dz_w3(km) / (dz_w3(km) + dz_w3(k));
      const r_def wm_wth = dz_w3(k) / (dz_w3(km) + dz_w3(k));
      const r_def ssq11 = 2.0 * (wp_w3 * idx2(k) * sq(u(2, 0, k) - u(0, 0, k)) +
                                 wm_w3 * idx2(km) * sq(u(2, 0, km) - u(0, 0, km)));
      const r_def ssq22 = 2.0 * (wp_w3 * idy2(k) * sq(-u(3, 0, k) + u(1, 0, k)) +
                                 wm_w3 * idy2(km) * sq(-u(3, 0, km) + u(1, 0, km)));
      const r_def ssq33 = 2.0 * (wp_wth * idz_w3_2(km) * sq(u(5, 0, km) - u(4, 0, km)) +
                                 wm_wth * idz_w3_2(k) * sq(u(5, 0, k) - u(4, 0, k)));
      const r_def ssq13 = (sq(idz_wth(k) * (u(0, 0, k) - u(0, 0, km)) + idx_w2(k, 0) * (u(4, 0, k) - u(4, 1, k))) +
                           sq(idz_wth(k) * (u(2, 0, k) - u(2, 0, km)) + idx_w2(k, 2) * (u(4, 3, k) - u(4, 0, k)))) /
                          2.0;
      const r_def ssq23 = (sq(idx_w2(k, 3) * (u(4, 4, k) - u(4, 0, k)) - idz_wth(k) * (u(3, 0, k) - u(3, 0, km))) +
                           sq(idx_w2(k, 1) * (u(4, 0, k) - u(4, 2, k)) - idz_wth(k) * (u(1, 0, k) - u(1, 0, km)))) /
                          2.0;
      const r_def ssq12up = ssq12_at(k);
      const r_def ssq12 = wp_w3 * ssq12up + wm_w3 * ssq12k;
      ssq12k = ssq12up;
      const r_def sum_sij = ssq11 + ssq22 + ssq33 + ssq13 + ssq23 + ssq12 + EPS;
      sh(b + k) = psy::sqrt(sum_sij);
    }
    sh(b + nlayers) = 0.0;
  }
};

}  // namespace gungho_model::smag
