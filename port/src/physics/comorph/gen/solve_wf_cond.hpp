// solve_wf_cond (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void solve_wf_cond(int n_points, int nc, int* index_ic_p, cond_params_type& cond_params, float* q_cond_p, float* n_cond_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* r_cond_p, float* wf_cond_p, float* resid_p);

}  // namespace lfric::physics::cm
