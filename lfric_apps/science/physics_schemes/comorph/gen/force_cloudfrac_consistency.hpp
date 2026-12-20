// force_cloudfrac_consistency (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void force_cloudfrac_consistency(int n_points, int n_points_super, float* cloudfracs_p);

}  // namespace lfric::physics::cm
