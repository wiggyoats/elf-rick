// cfl_limit_sum_ent (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cfl_limit_sum_ent(int ij_first, int ij_last, int n_points_res, int n_fields_tot, float* scaling_p, cmpr_type& res_source_cmpr, float* res_source_super_p, float* res_source_fields_p, float* sum_ent_k_p, float* sum_res_source_q_k_p);

}  // namespace lfric::physics::cm
