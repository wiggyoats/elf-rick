// solve_detrainment (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void solve_detrainment(int n_points, int nc, int* index_ic_p, float* mean_buoy_p, float* core_buoy_p, float* power_p, float* delta_tv_sub_p, float* x_edge_p, float* frac_p);
void solve_det_init_guesses(int n_points, float* x_edge_p, float* frac_p, float* mean_buoy_p, float* core_buoy_p, float* power_p, float* delta_tv_sub_p, float* x_edge_a_p, float* resid_a_p, float* x_edge_b_p, float* resid_b_p);

}  // namespace lfric::physics::cm
