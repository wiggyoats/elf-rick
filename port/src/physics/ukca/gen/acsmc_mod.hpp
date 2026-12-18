// acsmc_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsmc(double t, int jpwav, double* wavenm_p, double* amc_p);

}  // namespace lfric::physics::uk
