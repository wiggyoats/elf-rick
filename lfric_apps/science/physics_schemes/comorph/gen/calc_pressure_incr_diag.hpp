// calc_pressure_incr_diag (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_pressure_incr_diag(cmpr_type& cmpr, int* lb_p_p, int* ub_p_p, int* lb_d_p, int* ub_d_p, int ij_first, int ij_last, int k, int* k2_p, int* ij_p, float* frac_k2_from_k_p, double* pressure_p, double* pressure_incr_env_p);

}  // namespace lfric::physics::cm
