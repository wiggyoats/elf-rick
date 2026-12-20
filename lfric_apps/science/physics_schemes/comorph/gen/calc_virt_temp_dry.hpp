// calc_virt_temp_dry (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_virt_temp_dry_3d(int* lb_t_p, int* ub_t_p, double* temperature_p, int* lb_q_p, int* ub_q_p, double* q_vap_p, double* virt_temp_dry_p);
void calc_virt_temp_dry(int n_points, float* temperature_p, float* q_vap_p, float* virt_temp_dry_p);

}  // namespace lfric::physics::cm
