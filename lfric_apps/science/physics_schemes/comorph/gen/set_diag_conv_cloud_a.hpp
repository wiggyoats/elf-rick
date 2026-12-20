// set_diag_conv_cloud_a (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_diag_conv_cloud_a(int n_points, int n_points_env, int n_points_res, int n_points_prev, int n_points_next, int n_fields_tot, float* grid_prev_p, float* grid_next_p, float* frac_level_step_p, float* prev_virt_temp_p, float* next_virt_temp_p, float* prev_massflux_d_p, float* next_massflux_d_p, float* prev_radius_p, float* next_radius_p, float* par_prev_mean_p, float* par_next_mean_p, float* sublevs_p, int* i_next_p, int* i_sat_p, float* convcloud_super_p);

}  // namespace lfric::physics::cm
