// jules_land_sf_explicit (JULES jules/science/surface/jules_land_sf_explicit_jls.f90): explicit surface
// fluxes over land. Only the case without land points (land_pts = 0) is ported: everything that
// runs for an all-sea domain is the initialisation of the land-mean fields and of the neutral
// 10 m diagnostics.
#pragma once

#include "physics/jules/land_state.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

// Returns l_cdr10m_snow.
bool jules_land_sf_explicit(int land_pts, strnewsfdiag& sf_diag, V2<double> rhokm_land, V2<double> cd_land,
                            V2<double> ch_land);

// The land points (land_pts > 0) of jules_land_sf_explicit: everything the Fortran does on the land tiles for the
// LFRic configurations ported so far (jules_land_sf_explicit_jls.f90). Returns l_cdr10m_snow.
bool jules_land_sf_explicit_land(
    LandState& L, strnewsfdiag& sf_diag, V2<double> bq_1, V2<double> bt_1, V2<double> z1_uv, V2<double> z1_uv_top,
    V2<double> z1_tq, V2<double> z1_tq_top, V2<double> qw_1, V2<double> tl_1, V2<double> flandg,
    V2<double> charnock_w, V2<double> pstar, V2<double> lw_down, V2<double> zh, V2<double> ddmfx,
    V2<double> rhostar, V2<double> fqw_1, V2<double> ftl_1, V2<double> t1_sd, V2<double> q1_sd, V2<double> vshr,
    V2<double> vshr_land, V2<double> rhokm_land, V2<double> cdr10m, V2<double> cd_land, V2<double> ch_land,
    V2<double> photosynth_act_rad, V2<double> z_land);

}  // namespace lfric::physics
