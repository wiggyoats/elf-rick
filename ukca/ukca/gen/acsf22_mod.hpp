// acsf22_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void acsf22(double t, int jpwav, double* wavenm_p, double* af22_p);

}  // namespace lfric::physics::uk
