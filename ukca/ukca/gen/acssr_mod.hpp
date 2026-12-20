// acssr_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acssr(double tc, int jpwav, double* ao2sr_p);

}  // namespace lfric::physics::uk
