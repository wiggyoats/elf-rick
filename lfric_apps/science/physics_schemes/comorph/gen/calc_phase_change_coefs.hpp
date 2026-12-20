// calc_phase_change_coefs (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_phase_change_coefs(int n_points, int* nc_p, int* index_ic_p, lg* l_full_do_p, float* ref_temp_p, float* qsat_liq_ref_p, float* qsat_ice_ref_p, float* dqsatdt_liq_p, float* dqsatdt_ice_p, float* l_con_p, float* l_sub_p, float* l_fus_p, float* cp_tot_p, float* delta_t_p, float* delta_z_p, float* wind_w_p, float* prev_temp_p, float* kq_cond_p, float* kt_cond_p, float* wf_cond_p, float* q_loc_cond_p, float* dq_frz_cond_p, float* q_vap_p, float* coefs_cond_p, float* coefs_melt_p, float* coefs_cond_m_p, float* coefs_temp_p, float* coefs_q_vap_p);

}  // namespace lfric::physics::cm
