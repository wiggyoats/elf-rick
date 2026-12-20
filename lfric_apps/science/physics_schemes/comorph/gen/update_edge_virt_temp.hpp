// update_edge_virt_temp (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void update_edge_virt_temp(int n_points, int max_points, lg l_down, float* core_mean_ratio_p, float* sublevs_p, int* i_next_p, float* par_conv_super_p);

}  // namespace lfric::physics::cm
