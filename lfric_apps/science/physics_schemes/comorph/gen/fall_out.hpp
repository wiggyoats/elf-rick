// fall_out (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void fall_out_flux(int n_points, int nc, int* index_ic_p, float* wf_cond_p, float* delta_t_p, float* vert_len_p, float* dt_over_rhod_lz_p, float* q_cond_p, float* flux_cond_p, lg l_diags, int i_cond, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p);
void fall_out(int n_points, float* wf_cond_p, float* dt_over_lz_p, float* q_cond_in_p, float* q_cond_out_p);

}  // namespace lfric::physics::cm
