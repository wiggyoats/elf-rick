// set_par_cloudfrac (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void set_par_cloudfrac(int n_points, int n_points_cond, int n_points_cf, float* q_cond_super_p, float* cloudfracs_p);

}  // namespace lfric::physics::cm
