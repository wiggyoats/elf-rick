// wind_w_eqn (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void wind_w_eqn(int n_points, float* height_prev_p, float* height_1_p, float* height_2_p, float* tv_ex_1_p, float* tv_ex_2_p, float* delta_tv_1_p, float* delta_tv_2_p, float* env_tv_1_p, float* env_tv_2_p, float* par_w_drag_p, float* buoydz_p, float* wind_w_ex_p);

}  // namespace lfric::physics::cm
