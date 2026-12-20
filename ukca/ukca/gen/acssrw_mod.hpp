// acssrw_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void acssrw(double tc, int jw, int jpwav, double* ao2sr_p);

}  // namespace lfric::physics::uk
