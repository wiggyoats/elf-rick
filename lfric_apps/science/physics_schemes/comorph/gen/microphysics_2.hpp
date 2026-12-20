// microphysics_2 (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void microphysics_2(int n_points, int n_points_super, int* nc_p, int* index_ic_p, float* delta_t_p, float* vert_len_p, float* wf_cond_p, float* q_cond_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
