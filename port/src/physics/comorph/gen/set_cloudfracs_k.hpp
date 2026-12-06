// set_cloudfracs_k (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void set_cloudfracs_k(int max_points, int n_fields_tot, int k, cmpr_type& cmpr, float* fields_k_p, cloudfracs_type& cloudfracs, float* cloudfracs_k_p);

}  // namespace lfric::physics::cm
