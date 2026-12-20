// microphysics_1 (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void microphysics_1(int n_points, int n_points_super, int* nc_p, int* index_ic_p, float* ref_temp_p, float* qsat_liq_ref_p, float* dqsatdt_liq_p, float* delta_t_p, float* vert_len_p, float* rho_dry_p, float* rho_wet_p, float* cp_tot_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* q_loc_cond_p, float* wf_cond_p, float* kq_cond_p, float* kt_cond_p, float* dq_frz_cond_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p);

}  // namespace lfric::physics::cm
