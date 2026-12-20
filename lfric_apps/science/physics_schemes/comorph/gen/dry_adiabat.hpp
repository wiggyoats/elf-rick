// dry_adiabat (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void dry_adiabat_2d(int* lb_p_p, int* ub_p_p, double* pressure_1_p, double* pressure_2_p, int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, double* temperature_p);
void dry_adiabat(int n_points, int n_points_cond, float* pressure_1_p, float* pressure_2_p, float* q_vap_p, float* q_cond_super_p, float* temperature_p);

}  // namespace lfric::physics::cm
