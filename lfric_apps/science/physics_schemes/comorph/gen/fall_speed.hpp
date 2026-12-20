// fall_speed (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void fall_speed(int n_points, float area_coef, float rho_cond, float* rho_air_p, float* r_cond_p, float* wf_cond_p);

}  // namespace lfric::physics::cm
