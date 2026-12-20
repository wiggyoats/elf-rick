// calc_cond_temp (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_cond_temp(int n_points, int nc, int* index_ic_p, lg l_full_do, lg l_ice, float* qsat_liq_ref_p, float* qsat_ice_ref_p, float* dqsatdt_p, float* kq_cond_p, float* imp_temp_p, float* imp_q_vap_p, float* coefs_cond_p, float* cond_temp_p);

}  // namespace lfric::physics::cm
