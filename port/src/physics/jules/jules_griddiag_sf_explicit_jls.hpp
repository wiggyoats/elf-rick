// jules_griddiag_sf_explicit (JULES jules/science/surface/jules_griddiag_sf_explicit_jls.f90): grid-box
// means of the explicit surface fields (no land points, one sea-ice category).
#pragma once

#include "physics/jules/land_state.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_griddiag_sf_explicit(int land_pts, int nice_use, V2<double> bq_1, V2<double> bt_1, V2<double> flandg,
                                V2<double> rhostar_land, V2<double> rhostar_ssi, V2<double> zh, V2<double> z0msea,
                                V2<double> fqw_1, V2<double> ftl_1, V2<double> rhokm_land, V2<double> rhokm_ssi,
                                V2<double> vshr_land, V2<double> vshr_ssi, V2<double> cd_ssi, V2<double> cd_land,
                                V2<double> rib_sea, V3<double> rib_ice, V3<double> z0m_ice, V3<double> z0h_ice,
                                V2<double> z0h_sea, V2<double> ice_fract, V2<double> rhokh_1_sice, V3<double> rhokh_sice_ncats,
                                V2<double> rhokh_sea, V1<int> ssi_index, V2<int> sice_index_ncat,
                                V2<double> sice_frac_ncat, V1<int> sice_pts_ncat,
                                strnewsfdiag& sf_diag, V2<double> rhostar, V2<double> rhokm_1, V2<double> rib,
                                V2<double> fb_surf, V2<double> u_s, V2<double> blendht, V2<double> rhokh,
                                V2<double> h_blend_orog, V2<double> z0hssi, V2<double> z0mssi, V2<double> z0m_eff,
                                LandState* L = nullptr, V2<double> cdr10m = {});

}  // namespace lfric::physics
