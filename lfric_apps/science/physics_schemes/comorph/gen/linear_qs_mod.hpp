// linear_qs_mod (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void linear_qs_set_ref(int n_points, float* pressure_p, float* linear_qs_super_p);

}  // namespace lfric::physics::cm
