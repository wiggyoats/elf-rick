// finalise_init_parcel (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void finalise_init_parcel(int n_points, int nc, int* index_ic_p, float* q_vap_k_p, float* par_mean_p, float* par_core_p);

}  // namespace lfric::physics::cm
