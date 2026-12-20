// acsf12_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsf12(double t, double* wavenm_p, double* af12_p);

}  // namespace lfric::physics::uk
