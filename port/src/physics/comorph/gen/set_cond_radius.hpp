// set_cond_radius (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void set_cond_radius(int n_points, float r_min_cond, float rho_cond, float* q_cond_p, float* n_cond_p, float* r_cond_p);

}  // namespace lfric::physics::cm
