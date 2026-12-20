// toggle_melt (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void toggle_melt(int n_points, int nc, int* index_ic_p, lg l_switch_on, float* l_sub_p, float* l_fus_p, float* cp_tot_p, float* coefs_melt_p, float* coefs_cond_p, float* coefs_cond_m_p, float* coefs_temp_p, float* coefs_q_vap_p, lg* l_melt_p, float* coefs_cond_mlt_p, int i_ice, lg* l_trunc_mlt_p);

}  // namespace lfric::physics::cm
