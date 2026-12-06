// set_cp_tot (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void set_cp_tot(int n_points, int n_points_super, float* q_vap_p, float* q_cond_super_p, float* cp_tot_p);

}  // namespace lfric::physics::cm
