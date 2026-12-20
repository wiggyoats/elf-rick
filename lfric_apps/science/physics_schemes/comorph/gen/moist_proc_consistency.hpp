// moist_proc_consistency (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void moist_proc_consistency_1(cmpr_type& cmpr, int k, std::string call_string, int* nc_p, int* index_ic_p, lg* l_full_do_p, float* linear_qs_p, float* imp_temp_p, float* imp_q_vap_p, float* coefs_cond_p, float* kq_cond_p, float* dq_cond_p);
void moist_proc_consistency_2(cmpr_type& cmpr, int k, std::string call_string, float* imp_temp_p, float* imp_q_vap_p, float* temperature_p, float* q_vap_p, float* ref_temp_p, float* qsat_liq_ref_p, float* dq_cond_p, float* dq_melt_p, float* cp_tot_p);

}  // namespace lfric::physics::cm
