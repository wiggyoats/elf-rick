// set_region_cond_fields (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_region_cond_fields(int n_points, int nc, int* index_ic_p, int n_points_fields, int i_region, float* q_cond_loc_p, float* cf_ice_p, float* frac_r_p, float* fields_reg_p);

}  // namespace lfric::physics::cm
