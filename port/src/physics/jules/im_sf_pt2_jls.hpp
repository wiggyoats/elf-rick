// im_sf_pt2 (JULES jules/science/surface/im_sf_pt2_jls.f90): implicit increments to the surface
// fluxes for the new (non-oscillatory) boundary layer solver. Ported for a domain with no land
// points and no sea ice (land tiles and ice categories with a non-zero fraction throw).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

struct ImSfPt2Land {
  V1<int> land_index;
  V2<int> surft_index;
  V2<double> tile_frac, snow_surft, alpha1, ashtf_prime_surft, resft, fracaero_s, rhokh_surft;
  V2<double> dtstar_surft, fqw_surft, epot_surft, ftl_surft;
};

void im_sf_pt2(int land_pts, int nsurft, V1<int> surft_pts, V2<double> flandg, int nice_use, V2<double> ice_fract,
               V3<double> ice_fract_cat, double r_gamma, V2<double> alpha1_sea, V3<double> alpha1_sice,
               V3<double> ashtf_prime, V2<double> ashtf_prime_sea, V3<double> dtstar_sice, V2<double> dtstar_sea,
               V3<double> rhokh1_sice, V2<double> rhokh1_sea, V2<double> ctctq1, V2<double> dqw1_1,
               V2<double> dtl1_1, V2<double> fqw_gb, V2<double> ftl_gb, V3<double> fqw_ice, V3<double> ftl_ice,
               V2<double> e_sea, V2<double> h_sea, bool l_correct, ImSfPt2Land* L = nullptr);

}  // namespace lfric::physics
