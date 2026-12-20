// stdev1 (JULES jules/science/surface/stdev1.f90): standard deviations of level-1 temperature and humidity.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void stdev1(int points, int surft_pts, V1<int> pts_index, V1<int> surft_index, V2<double> fld_sea, V2<double> bq_1,
            V2<double> bt_1, V1<double> fqw_1, V1<double> ftl_1, V1<double> rhokm_1, V2<double> rhostar,
            V2<double> vshr, V1<double> z0m, V2<double> z1_tq, V1<double> tile_frac, V2<double> q1_sd,
            V2<double> t1_sd);

}  // namespace lfric::physics
