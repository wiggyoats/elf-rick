// calc_turb_perts (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_turb_perts(int n_points, int n_points_super, float* turb_super_p, float* turb_pert_fields_p);

}  // namespace lfric::physics::cm
