// calc_virt_temp (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_virt_temp_3d(int* lb_t_p, int* ub_t_p, double* temperature_p, int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, double* virt_temp_p);
void calc_virt_temp(int n_points, int n_points_super, float* temperature_p, float* q_vap_p, float* q_cond_super_p, float* virt_temp_p);

}  // namespace lfric::physics::cm
