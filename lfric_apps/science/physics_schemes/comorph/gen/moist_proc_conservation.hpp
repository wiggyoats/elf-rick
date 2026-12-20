// moist_proc_conservation (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void moist_proc_conservation(cmpr_type& cmpr, int k, std::string call_string, int n_points_super, float* dt_over_rhod_lz_p, float* q_cond_p, float* q_vap_p, float* temperature_p, float* wind_u_p, float* wind_v_p, float* wind_w_p, float* flux_cond_p, float* fall_temp_p, float* fall_wind_u_p, float* fall_wind_v_p, float* fall_wind_w_p, A2<float>& cons_vars);

}  // namespace lfric::physics::cm
