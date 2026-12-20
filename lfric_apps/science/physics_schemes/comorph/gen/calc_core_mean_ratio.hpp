// calc_core_mean_ratio (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_core_mean_ratio(int n_points, int n_points_super, lg l_down, float* par_mean_virt_temp_p, float* par_core_virt_temp_p, float* par_conv_super_p, float* core_mean_ratio_p);

}  // namespace lfric::physics::cm
