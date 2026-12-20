// acsn2o_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void acsn2o(double t, int jpwav, double* wavenm_p, double* an2o_p);

}  // namespace lfric::physics::uk
