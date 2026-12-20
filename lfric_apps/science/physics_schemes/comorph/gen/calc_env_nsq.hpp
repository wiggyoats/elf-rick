// calc_env_nsq (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_env_nsq(int n_points, int n_points_env, lg l_to_full_level, float* env_prev_virt_temp_p, float* env_next_virt_temp_p, float* grid_prev_p, float* grid_next_p, float* env_k_fields_p, float* nsq_dry_p);

}  // namespace lfric::physics::cm
