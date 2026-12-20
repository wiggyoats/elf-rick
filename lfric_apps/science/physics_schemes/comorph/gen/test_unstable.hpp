// test_unstable (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void test_unstable(double* virt_temp_1_p, double* virt_temp_2_p, int* lb_z_p, int* ub_z_p, double* height_1_p, double* height_2_p, int* lb_p_p, int* ub_p_p, double* pressure_1_p, double* pressure_2_p, int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, int* lb_t_p, int* ub_t_p, double* temperature_p, lg* l_init_poss_p);

}  // namespace lfric::physics::cm
