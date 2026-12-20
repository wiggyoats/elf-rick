// calc_env_regions (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_env_regions(int n_points, int n_points_super, cmpr_type& cmpr, int k, std::string call_string, float* pressure_p, float* cloudfracs_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* frac_r_p, float* temperature_r_p, float* q_vap_r_p, float* q_cond_loc_p, genesis_diags_type& genesis_diags, float* diags_super_p, float* delta_temp_neut_p, float* delta_qvap_neut_p);

}  // namespace lfric::physics::cm
