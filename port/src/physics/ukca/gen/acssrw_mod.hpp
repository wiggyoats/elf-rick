// acssrw_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acssrw(double tc, int jw, int jpwav, double* ao2sr_p);

}  // namespace lfric::physics::uk
