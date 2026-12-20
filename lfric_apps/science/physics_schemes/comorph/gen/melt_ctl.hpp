// melt_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void melt_ctl(int n_points, int* nc_p, int* index_ic_p, float* linear_qs_p, float* cp_tot_p, float* l_sub_p, float* l_fus_p, float* temperature_p, float* q_vap_p, float* kq_cond_p, float* kt_cond_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_cond_m_p, float* dq_melt_p, lg* l_melt_p, float* coefs_temp_p, float* coefs_q_vap_p, float* imp_temp_p, float* imp_q_vap_p, int* nc_in_p, int* index_ic_in_p, lg* l_trunc_mlt_p);

}  // namespace lfric::physics::cm
