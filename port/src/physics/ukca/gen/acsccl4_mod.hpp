// acsccl4_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsccl4(double t, int jpwav, double* wavenm_p, double* accl4_p);

}  // namespace lfric::physics::uk
