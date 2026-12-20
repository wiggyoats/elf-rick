// calc_sat_height (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_sat_height(int n_points, int n_points_sublevs, lg l_mean_with_core, lg l_down, int j_buoy, float* prev_ss_p, float* next_ss_p, float* prev_tvl_p, float* next_tvl_p, int* i_next_p, int* i_sat_p, float* sublevs_p, int* i_core_sat_p);

}  // namespace lfric::physics::cm
