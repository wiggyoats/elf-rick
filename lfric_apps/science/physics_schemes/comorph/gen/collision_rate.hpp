// collision_rate (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void collision_rate_cmpr(int n_points, int nc, int* index_ic_p, float* q_cond_1_p, float* n_cond_2_p, float* r_cond_1_p, float* r_cond_2_p, float* wf_cond_1_p, float* wf_cond_2_p, float* delta_t_p, float* rho_dry_p, float* rho_wet_p, float rho_cond_1, float rho_cond_2, float area_coef_1, float area_coef_2, float* dq_col_p);
void collision_rate(int n_points, float* q_cond_1_p, float* n_cond_2_p, float* r_cond_1_p, float* r_cond_2_p, float* wf_cond_1_p, float* wf_cond_2_p, float* delta_t_p, float* rho_dry_p, float* rho_wet_p, float rho_cond_1, float rho_cond_2, float area_coef_1, float area_coef_2, float* dq_col_p);

}  // namespace lfric::physics::cm
