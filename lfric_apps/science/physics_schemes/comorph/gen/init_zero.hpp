// init_zero (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void init_zero_2d(int* lb_p, int* ub_p, double* field_p);
void init_zero_3d(int* lb_p, int* ub_p, double* field_p);
void init_zero_cmpr(cmpr_type& cmpr, int* lb_p, int* ub_p, double* field_p);

}  // namespace lfric::physics::cm
