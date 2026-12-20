// decompress (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void decompress(cmpr_type& cmpr, float* field_cmpr_p, int* lb_p, int* ub_p, double* field_full_p);

}  // namespace lfric::physics::cm
