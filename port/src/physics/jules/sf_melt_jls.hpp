// sf_melt (JULES jules/science/surface/sf_melt_jls.f90): snow/ice melting on the surface tiles
// (i_fix_neg_snow = none only).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sf_melt(int points, V1<int> pts_index, V1<int> surft_index, int surft_pts, V2<double> fld_sea,
             V1<double> alpha1, V1<double> ashtf_prime, V2<double> dtrdz_1, V1<double> fracs, V1<double> resft,
             V1<double> rhokh_1, V1<double> tile_frac, double timestep, double r_gamma, V1<double> ei_surft,
             V2<double> fqw_1, V2<double> ftl_1, V1<double> fqw_surft, V1<double> ftl_surft,
             V1<double> tstar_surft, V1<double> snow_surft, V1<double> snowdepth, V1<double> melt_surft,
             V1<double> snowinc_surft);

}  // namespace lfric::physics
