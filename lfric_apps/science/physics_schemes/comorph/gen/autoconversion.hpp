// autoconversion (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void autoconversion(int n_points, int nc, int* index_ic_p, float* delta_t_p, float* vert_len_p, float* wf_cond1_p, float* q_cond1_p, float* q_cond2_p, lg l_diags, diags_cond_type& diags_cond1, diags_cond_type& diags_cond2, int n_points_diag, int n_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
