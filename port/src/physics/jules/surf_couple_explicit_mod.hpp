// surf_couple_explicit (JULES jules/control/shared/surf_couple_explicit_mod.f90): the explicit
// surface scheme (lsm_id = jules), for a domain with no land points.
#pragma once

#include "physics/jules/land_state.hpp"
#include "physics/jules/modules/jules_exp_types_mod.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

struct SurfCoupleExplicitFields {
  V2<double> bq_1, bt_1, fqw_1, ftl_1, rhokm_1, rhokm_land, rhokm_ssi, cdr10m, alpha1_sea, ashtf_prime_sea, rhokh,
      rhokh_sea, dtstar_sea, z0hssi, z0mssi, chr1p5m_sice, charnock_w, flandg, z1_uv_top, z1_tq_top, ddmfx,
      recip_l_mo_sea, rib, flandfac, fseafac, fb_surf, u_s, t1_sd, q1_sd, rhostar, vshr, z0m_scm, z0h_scm;
  V3<double> radnet_sice, alpha1_sice, ashtf_prime, rhokh_sice, dtstar_sice;
  V2<double> photosynth_act_rad;
  LandState* land = nullptr;
};

void surf_couple_explicit(int land_pts, int nice_use, int ssi_pts, int sea_pts, bool l_spec_z0,
                          strnewsfdiag& sf_diag, SurfCoupleExplicitFields& f, ainfo_type& ainfo, coastal_type& coast,
                          jules_vars_type& jules_vars, fluxes_type& fluxes, forcing_type& forcing,
                          progs_type& progs);

}  // namespace lfric::physics
