// ukca_wetdep (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_wetdep(double* wetrt_p, int n_points);

}  // namespace lfric::physics::uk
