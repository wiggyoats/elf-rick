// acsh2o2_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsh2o2(double temp, int jpwav, double* wavenm_p, double* ah2o2_p);

}  // namespace lfric::physics::uk
