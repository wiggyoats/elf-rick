// moist_proc (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void moist_proc(int n_points, int n_points_super, float* linear_qs_p, float* delta_z_p, float* delta_t_p, float* vert_len_p, float* wind_w_excess_p, float* dt_over_rhod_lz_p, float* pressure_p, float* prev_temp_p, float* fallin_wind_u_p, float* fallin_wind_v_p, float* fallin_wind_w_p, float* fallin_temp_p, float* wind_u_p, float* wind_v_p, float* wind_w_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* flux_cond_p, cmpr_type& cmpr, int k, std::string call_string, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
