// env_half_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void env_half_interp(int k_full, int k_half, int n_points_super, cmpr_type& cmpr, V3<double>& height_full, float* height_k_p, float* height_half_p, V3<double>& wind_w, double* virt_temp_half_p, float* wind_w_k_p, float* env_half_p);

}  // namespace lfric::physics::cm
