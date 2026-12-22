// The kernels of pmsl_alg (interfaces/physics_schemes_interface: pmsl_kernel_mod, pmsl_fgeo_kernel_mod, pmsl_ffunc_kernel_mod,
// pmsl_solve_kernel_mod), each a functor with the Fortran's metadata, run by psy::invoke from pmsl.cpp. The planet's constants, module variables in
// the Fortran, are members. Every operation is in the Fortran's order.
//
// A CROSS2D stencil's branches are W, S, E, N (the Fortran's 1 to 4). Its size counts the cell itself: 1 at the edge of a limited area.
#pragma once

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::pmsl_k {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CROSS2D;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::STENCIL;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;

inline constexpr int branch_W = 0, branch_S = 1, branch_E = 2, branch_N = 3;

// pmsl_code: the pressure and the temperature at mean sea level under the lowest level, with the temperature at `levelupper` and a fixed lapse rate
struct pmsl_kernel {
  static constexpr const char* name = "pmsl";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, W3),                             // exner_w3
                                              field(GH_REAL, GH_READ, Wtheta),                         // exner_wth
                                              field(GH_REAL, GH_READ, Wtheta),                         // theta_wth
                                              field(GH_REAL, GH_READ, W3),                             // height_w3
                                              field(GH_REAL, GH_READ, Wtheta),                         // height_wth
                                              psy::scalar(GH_INTEGER, GH_READ),                        // levelupper
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),    // pmsl
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)));   // t_at_mean_sea_level
  static constexpr auto operates_on = psy::CELL_COLUMN;
  r_def p_zero, recip_kappa, lapse, power;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in<>& exner_w3, const psy::in<>& exner_wth, const psy::in<>& theta_wth,
                               const psy::in<>& height_w3, const psy::in<>& height_wth, const int levelupper, const psy::out<>& pmsl,
                               const psy::out<>& t_at_mean_sea_level) const {
    const r_def pressure = p_zero * psy::pow(exner_w3(0, 0), recip_kappa);
    const r_def t_ref_level_1 =
        theta_wth(0, levelupper) * exner_wth(0, levelupper) + lapse * (height_wth(0, levelupper) - height_w3(0, 0));
    const r_def t_msl = t_ref_level_1 + lapse * height_w3(0, 0);
    t_at_mean_sea_level(0, 0) = t_msl;
    pmsl(0, 0) = pressure * psy::pow(t_msl / t_ref_level_1, power);
  }
};

// pmsl_fgeo_code: f times the geostrophic wind at the surface, and the exner pressure at mean sea level
struct pmsl_fgeo_kernel {
  static constexpr const char* name = "pmsl_fgeo";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS2D)),        // exner
                                              field(GH_REAL, GH_READ, Wtheta),                          // theta
                                              field(GH_REAL, GH_READ, Wtheta, STENCIL(CROSS2D)),        // height_wth
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),      // pmsl
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),      // t_msl
                                              field(GH_REAL, GH_READ, W2),                              // dx_at_w2
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),     // f_vg
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),     // f_ug
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)));    // exner_m
  static constexpr auto operates_on = psy::CELL_COLUMN;
  r_def p_zero, kappa, grcp;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in_stencil2d<>& exner, const psy::in<>& theta,
                               const psy::in_stencil2d<>& height_wth, const psy::in<>& pmsl, const psy::in<>& t_at_mean_sea_level,
                               const psy::in<>& dx_at_w2, const psy::out<>& f_vg, const psy::out<>& f_ug, const psy::out<>& exner_m) const {
    const r_def exner_msl = psy::pow(pmsl(0, 0) / p_zero, kappa);
    exner_m(0, 0) = exner_msl;
    const r_def theta_m = t_at_mean_sea_level(0, 0) / exner_msl;
    const r_def idx = 1.0 / (dx_at_w2(0, 0) + dx_at_w2(2, 0)), idy = 1.0 / (dx_at_w2(1, 0) + dx_at_w2(3, 0));

    // (the size of a branch is the index, one-based, of its outer cell: the neighbour, or the cell itself at the edge of a limited area)
    const int xp1 = exner.size(branch_E), xm1 = exner.size(branch_W);
    r_def fac = xp1 == 1 || xm1 == 1 ? 2.0 : 1.0;
    f_vg(0, 0) = fac * idx *
                 (grcp * (height_wth(branch_E, xp1 - 1, 0, 0) - height_wth(branch_W, xm1 - 1, 0, 0)) +
                  theta(0, 0) * (exner(branch_E, xp1 - 1, 0, 0) - exner(branch_W, xm1 - 1, 0, 0))) /
                 theta_m;

    const int yp1 = exner.size(branch_N), ym1 = exner.size(branch_S);
    fac = yp1 == 1 || ym1 == 1 ? 2.0 : 1.0;
    f_ug(0, 0) = fac * idy *
                 (grcp * (height_wth(branch_N, yp1 - 1, 0, 0) - height_wth(branch_S, ym1 - 1, 0, 0)) +
                  theta(0, 0) * (exner(branch_N, yp1 - 1, 0, 0) - exner(branch_S, ym1 - 1, 0, 0))) /
                 theta_m;
  }
};

// pmsl_ffunc_code: the divergence of (f_vg, f_ug), with the neighbours' components turned to this cell's panel
struct pmsl_ffunc_kernel {
  static constexpr const char* name = "pmsl_ffunc";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, W2),                                            // dx_at_w2
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),  // f_vg
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),  // f_ug
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(9), STENCIL(CROSS2D)),  // panel_id
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)));                  // f_func
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in<>& dx_at_w2, const psy::in_stencil2d<>& f_vg, const psy::in_stencil2d<>& f_ug,
                               const psy::in_stencil2d<>& panel_id, const psy::out<>& f_func) const {
    const int cell_panel = static_cast<int>(panel_id(0, 0, 0, 0));
    r_def loc_vg[4], loc_ug[4];
    for (int branch = 0; branch < 4; ++branch) {
      const int stencil_panel = static_cast<int>(panel_id(branch, panel_id.size(branch) - 1, 0, 0));
      const r_def vg = f_vg(branch, f_vg.size(branch) - 1, 0, 0), ug = f_ug(branch, f_ug.size(branch) - 1, 0, 0);
      switch (10 * cell_panel + stencil_panel) {
        case 41: case 32: case 16: case 25: case 64: case 53:
          loc_vg[branch] = -ug;
          loc_ug[branch] = vg;
          break;
        case 14: case 23: case 61: case 52: case 46: case 35:
          loc_vg[branch] = ug;
          loc_ug[branch] = -vg;
          break;
        default:
          loc_vg[branch] = vg;
          loc_ug[branch] = ug;
      }
    }
    const r_def idx = 1.0 / (dx_at_w2(0, 0) + dx_at_w2(2, 0)), idy = 1.0 / (dx_at_w2(1, 0) + dx_at_w2(3, 0));
    f_func(0, 0) = idx * (loc_vg[branch_E] - loc_vg[branch_W]) + idy * (loc_ug[branch_N] - loc_ug[branch_S]);
  }
};

// pmsl_solve_code: one Jacobi sweep of the Poisson equation for the exner pressure where the surface is higher than 500 m, and a copy elsewhere (and at
// the edge of a limited area). On the owned cells and the halo to the depth the algorithm gives.
struct pmsl_solve_kernel {
  static constexpr const char* name = "pmsl_solve";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, W2),                                            // dx_at_w2
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),                    // f_func
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1), STENCIL(CROSS2D)),  // exner_in
                                              field(GH_REAL, GH_READ, Wtheta),                                        // height_wth
                                              field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)));                  // exner_out
  static constexpr auto operates_on = psy::OWNED_AND_HALO_CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column&, const psy::in<>& dx_at_w2, const psy::in<>& f_func, const psy::in_stencil2d<>& exner_in,
                               const psy::in<>& height_wth, const psy::out<>& exner_out) const {
    constexpr r_def pmsl_smooth_height = 500.0;
    const bool inside = exner_in.size(0) >= 2 && exner_in.size(1) >= 2 && exner_in.size(2) >= 2 && exner_in.size(3) >= 2;
    if (height_wth(0, 0) > pmsl_smooth_height && inside) {
      const r_def dx = (dx_at_w2(0, 0) + dx_at_w2(2, 0)) / 2.0, dy = (dx_at_w2(1, 0) + dx_at_w2(3, 0)) / 2.0;
      const r_def dx2 = dx * dx, dy2 = dy * dy;
      const r_def pre_factor = (dx2 * dy2) / (2.0 * dx2 + 2.0 * dy2);
      exner_out(0, 0) = pre_factor * ((1.0 / dx2) * (exner_in(branch_W, 1, 0, 0) + exner_in(branch_E, 1, 0, 0)) +
                                      (1.0 / dy2) * (exner_in(branch_S, 1, 0, 0) + exner_in(branch_N, 1, 0, 0)) - f_func(0, 0));
    } else {
      exner_out(0, 0) = exner_in(0, 0, 0, 0);
    }
  }
};

// The built-in inc_X_powreal_a: x = x**a
struct inc_X_powreal_a_kernel {
  static constexpr const char* name = "inc_X_powreal_a";
  static constexpr auto meta_args = psy::args(field(GH_REAL, psy::GH_READWRITE, psy::ANY_SPACE(1)), psy::scalar(GH_REAL, GH_READ));
  static constexpr auto operates_on = psy::DOF;
  LFRIC_KERNEL void operator()(r_def& x, const r_def a) const { x = psy::pow(x, a); }
};

}  // namespace gungho_model::pmsl_k
