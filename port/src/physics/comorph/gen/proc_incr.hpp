// proc_incr (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void proc_incr(int n_points, int nc, int* index_ic_p, lg l_full_do, float* imp_temp_p, float* imp_q_vap_p, float* coefs_p, float* dq_proc_p);

}  // namespace lfric::physics::cm
