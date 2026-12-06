// screen_tq (JULES jules/science/surface/screen_tq_jls.f90): 1.5 m temperature and humidity.
// Ported for sea points only (no land tiles) with the decoupled transitional screen temperature
// diagnostic (iscrntdiag = decoupled_trans) and l_mr_physics. Only what feeds the decoupled screen
// temperature state is computed (the grid-box 1.5 m diagnostics are stored in sf_diag, whose fields no
// output of jules_imp uses because the diagnostics are not requested).
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

// The land-tile arguments of screen_tq (all (land_pts, nsurft) except where noted).
struct ScreenTqLand {
  V1<int> land_index;
  V2<int> surft_index;
  V1<int> surft_pts;
  V2<double> tile_frac, resft, chr1p5m, tstar_surft, z0h_surft, z0m_surft, tstar_surft_old, tscrndcl_surft;
};

void screen_tq(int land_pts, int nsurft, V2<double> flandg, strnewsfdiag& sf_diag, V2<double> chr1p5m_sice,
               V2<double> pstar, V2<double> qw_1, V2<double> tl_1, V2<double> tstar_ssi, V2<double> z0hssi,
               V2<double> z0mssi, V2<double> z1, V2<double> tstar_ssi_old, double co2_mmr, V2<double> f3_at_p,
               V2<double> ustargbm, V2<double> rho1, V2<double> tscrndcl_ssi, V2<double> tstbtrans,
               bool l_mr_physics, ScreenTqLand* L = nullptr);

}  // namespace lfric::physics
