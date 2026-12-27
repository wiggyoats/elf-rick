// sf_diags_mod (JULES jules/science/surface/sf_diags_mod.f90): the surface diagnostics type,
// reduced to the members used by the explicit scheme on the sea/sea-ice path (every other
// diagnostic switch is .false. in this configuration: alloc_sf_expl leaves the switches
// unchanged for model_type = mt_lfric, and none is requested).
#pragma once

#include "support/farray.hpp"

namespace lfric::physics {

struct strnewsfdiag {
  bool l_z0h_eff_gb = false, l_z0m_gb = false, su10 = false, sv10 = false, sfme = false, st1p5 = false, sq1p5 = false,
       l_t10m = false, l_q10m = false, suv10m_n = false, l_radnet_sea = false, l_cd_ssi = false, l_ch_ssi = false,
       l_tau_1 = false, l_tau_surft = false, l_ra = false, l_et_stom = false, l_et_stom_surft = false;
  bool simlt = false, smlt = false;
  A2<double> z0m_gb, z0h_eff_gb, cdr10m_n, cd10m_n, chr10m;
  // 1.5 m screen diagnostics (screen_tq fills them when l_screen_store; unallocated otherwise)
  bool l_screen_store = false;
  A2<double> t1p5m, q1p5m, t1p5m_ssi, q1p5m_ssi, t1p5m_surft, q1p5m_surft;
  // the snow melt's heat flux (smlt), and the longwave fluxes of the land tiles and the sea-ice categories (unallocated otherwise)
  bool l_lw_surft = false, l_lw_up_sice_weighted_cat = false;
  A2<double> snomlt_surf_htf, lw_up_surft, lw_down_surft;
  A3<double> lw_up_sice_weighted_cat;
  bool l_snice = false;  // snow mass-balance diagnostics (snow_jls throws if set)
};

}  // namespace lfric::physics
