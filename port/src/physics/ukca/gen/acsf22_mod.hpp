// acsf22_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsf22(double t, int jpwav, double* wavenm_p, double* af22_p);

}  // namespace lfric::physics::uk
