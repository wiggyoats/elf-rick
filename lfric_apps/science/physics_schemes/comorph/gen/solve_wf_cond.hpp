// solve_wf_cond (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void solve_wf_cond(int n_points, int nc, int* index_ic_p, cond_params_type& cond_params, float* q_cond_p, float* n_cond_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* r_cond_p, float* wf_cond_p, float* resid_p);
void resid_of_wf_cond(int nc, int n_points, int n_real_sca, int n_real_arr, float* args_real_sca_p, float* args_real_arr_p, float* wf_cond_p, float* resid_p);

}  // namespace lfric::physics::cm
