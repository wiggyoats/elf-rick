// modify_coefs_liq (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void modify_coefs_liq(int n_points, int nc_cor, int* index_ic_cor_p, lg l_any_melt, int i_liq, float* l_con_p, float* cp_tot_p, float* q_cond_p, lg* l_melt_p, lg* l_trunc_mlt_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_temp_p, float* coefs_q_vap_p);

}  // namespace lfric::physics::cm
