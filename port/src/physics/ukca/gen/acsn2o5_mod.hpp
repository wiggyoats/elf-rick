// acsn2o5_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsn2o5(double t, int jpwav, double* wavenm_p, double* an2o5_p);

}  // namespace lfric::physics::uk
