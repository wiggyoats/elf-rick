// diff_field (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void diff_field_cmpr(cmpr_type& cmpr, int* lb_in_p, int* ub_in_p, double* field_in_p, int* lb_out_p, int* ub_out_p, double* field_out_p);

}  // namespace lfric::physics::cm
