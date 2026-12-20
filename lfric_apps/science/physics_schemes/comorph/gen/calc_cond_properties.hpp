// calc_cond_properties (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_cond_properties_cmpr(int n_points, int nc, int* index_ic_p, cond_params_type& cond_params, float* ref_temp_p, float* q_cond_p, float* rho_dry_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* kq_cond_p, float* kt_cond_p);
void calc_cond_properties(int n_points, cond_params_type& cond_params, float* ref_temp_p, float* q_cond_p, float* rho_dry_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* kq_cond_p, float* kt_cond_p);

}  // namespace lfric::physics::cm
