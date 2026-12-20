// init_sublevs (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void init_sublevs(int n_points, int n_points_super, lg l_down, float* prev_height_p, float* next_height_p, float* env_prev_super_p, float* env_next_super_p, float* par_mean_virt_temp_p, float* par_core_virt_temp_p, float* par_mean_wind_w_p, float* par_core_wind_w_p, float* par_prev_super_p, float* par_conv_super_p, float* delta_tv_p, float* sum_massflux_det_p, float* sublevs_p, int* i_next_p, int* i_sat_p, int* i_core_sat_p);

}  // namespace lfric::physics::cm
