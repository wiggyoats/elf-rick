// jules_grid_update_implicit (JULES jules/science/surface/jules_grid_update_implicit_jls.f90): implicit
// update of the grid-box surface fluxes (calls im_sf_pt2).
#pragma once

#include "physics/jules/land_state.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void jules_grid_update_implicit(int land_pts, int nice_use, V1<int> surft_pts, int nsurft, V2<double> flandg,
                                V2<double> ice_fract, V3<double> ice_fract_ncat, double r_gamma,
                                V2<double> alpha1_sea, V3<double> alpha1_sice, V3<double> ashtf_prime,
                                V2<double> ashtf_prime_sea, V3<double> rhokh_sice, V2<double> rhokh_sea,
                                V2<double> ctctq1, V2<double> dqw1_1, V2<double> dtl1_1, bool l_correct,
                                V3<double> fqw_ice, V3<double> ftl_ice, V3<double> dtstar_sice,
                                V2<double> dtstar_sea, V2<double> fqw_1, V2<double> ftl_1, V2<double> e_sea,
                                V2<double> h_sea, V3<double> ice_fract_cat_use, LandState* LS = nullptr);

}  // namespace lfric::physics
