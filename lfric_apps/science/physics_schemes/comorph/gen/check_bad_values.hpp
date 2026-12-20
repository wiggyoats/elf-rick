// check_bad_values (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void check_bad_values_3d(int* lb_p, int* ub_p, double* field_p, std::string where_string, std::string field_name, float* field_min_p, float* field_max_p, lg* l_half_p, lg* l_init_p);
void check_bad_values_cmpr(cmpr_type& cmpr, int k, float* field_p, std::string where_string, std::string field_name, float* field_min_p, float* field_max_p, int* i_check_bad_p);

}  // namespace lfric::physics::cm
