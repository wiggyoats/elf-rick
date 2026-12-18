// pft_sparm_jls_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void pft_sparm(int land_pts, int ipft, int surft_pts, int* surft_index_p, double* canht_p, double* lai_p, double* catch__p, double* z0_p);

}  // namespace lfric::physics::uk
