// compress (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void compress(cmpr_type& cmpr, int* lb_p, int* ub_p, double* field_full_p, float* field_cmpr_p);

}  // namespace lfric::physics::cm
