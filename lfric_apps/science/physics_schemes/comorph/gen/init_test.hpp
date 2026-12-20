// init_test (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void init_test(grid_type& grid, fields_type& fields, double* virt_temp_p, lg* l_init_poss_p);
void moist_test(int* lb_p, int* ub_p, double* qc_p, lg* l_init_poss_p);

}  // namespace lfric::physics::cm
