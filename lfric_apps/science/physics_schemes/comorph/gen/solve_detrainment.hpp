// solve_detrainment (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void solve_detrainment(int n_points, int nc, int* index_ic_p, float* mean_buoy_p, float* core_buoy_p, float* power_p, float* delta_tv_sub_p, float* x_edge_p, float* frac_p);
void solve_det_init_guesses(int n_points, float* x_edge_p, float* frac_p, float* mean_buoy_p, float* core_buoy_p, float* power_p, float* delta_tv_sub_p, float* x_edge_a_p, float* resid_a_p, float* x_edge_b_p, float* resid_b_p);
void resid_of_x_edge(int nc, int n_points, int n_real_sca, int n_real_arr, float* args_real_sca_p, float* args_real_arr_p, float* x_edge_p, float* resid_p);

}  // namespace lfric::physics::cm
