// ukca_drydep (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_drydep(int nlev, double* dryrt_p, int n_points);

}  // namespace lfric::physics::uk
