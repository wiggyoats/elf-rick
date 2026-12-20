// calc_fields_next (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_fields_next(int n_points, int n_points_super, float* grid_k_p, float* grid_next_p, float* grid_kpdk_p, float* fields_k_p, float* fields_kpdk_p, float* tl_k_p, float* qt_k_p, float* tl_next_p, float* qt_next_p, float* winds_next_p);

}  // namespace lfric::physics::cm
