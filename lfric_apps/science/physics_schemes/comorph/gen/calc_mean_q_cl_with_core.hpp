// calc_mean_q_cl_with_core (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_mean_q_cl_with_core(int n_points, int n_points_super, int n_fields_tot, float* core_q_cl_p, float* core_mean_ratio_p, float* par_mean_fields_p);

}  // namespace lfric::physics::cm
