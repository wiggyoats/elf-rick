// solve_tq (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void solve_tq(int n_points, lg l_full_do, float* ref_temp_p, float* qsat_liq_ref_p, float* coefs_temp_p, float* coefs_q_vap_p, float* temperature_p, float* q_vap_p, float* imp_temp_p, float* imp_q_vap_p, float* kq_cond_p, float* kt_cond_p, float* coefs_cond_p, float* coefs_cond_m_p, float* coefs_melt_p, int* nc_p, int* index_ic_p);

}  // namespace lfric::physics::cm
