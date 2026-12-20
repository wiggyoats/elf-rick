// modify_coefs_ice (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void modify_coefs_ice(int n_points, int nc_cor, int* index_ic_cor_p, float* l_sub_p, float* l_fus_p, float* cp_tot_p, float* q_cond_p, float* dq_cond_p, float* dq_melt_p, lg* l_melt_p, float* coefs_cond_p, float* coefs_melt_p, float* coefs_cond_m_p, float* coefs_temp_p, float* coefs_q_vap_p);

}  // namespace lfric::physics::cm
