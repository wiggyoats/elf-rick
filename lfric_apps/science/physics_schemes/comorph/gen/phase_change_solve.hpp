// phase_change_solve (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void phase_change_solve(int n_points, int n_points_super, int* nc_p, int* index_ic_p, cmpr_type& cmpr, int k, std::string call_string, float* linear_qs_p, float* delta_z_p, float* delta_t_p, float* wind_w_p, float* prev_temp_p, float* kq_cond_p, float* kt_cond_p, float* wf_cond_p, float* dq_frz_cond_p, float* q_loc_cond_p, float* q_cond_p, float* cp_tot_p, float* temperature_p, float* q_vap_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
