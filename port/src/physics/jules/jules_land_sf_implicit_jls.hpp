// jules_land_sf_implicit (JULES jules/science/surface/jules_land_sf_implicit.jls.f90): implicit
// land surface update.
//
// jules_land_sf_implicit handles a domain with no land points (the land loops are empty, only the
// grid-box zeroing remains). jules_land_sf_implicit_land handles land points (l_flake_model, l_skyview,
// l_neg_tstar, water tracers and the snow-melt and lh_land diagnostics are not ported: they throw).
#pragma once

#include "physics/jules/land_state.hpp"
#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_land_sf_implicit(int land_pts, V2<double> ei_land, V2<double> surf_ht_flux_land);

void jules_land_sf_implicit_land(LandState& L, V2<double> flandg, double r_gamma, V2<double> dtrdz_charney_grid_1,
                                 V2<double> lw_down, V2<double> fqw_1, V2<double> ftl_1, strnewsfdiag& sf_diag,
                                 V2<double> ei_land, V2<double> surf_ht_flux_land, V2<double> tstar_land);

}  // namespace lfric::physics
