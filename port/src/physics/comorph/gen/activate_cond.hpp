// activate_cond (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void activate_cond(int n_points, int& nc, int* index_ic_p, float* qsat_liq_ref_p, float* dqsatdt_liq_p, float* ref_temp_p, float* temperature_p, float* q_vap_p, float* q_cond_p);

}  // namespace lfric::physics::cm
