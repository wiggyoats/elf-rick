// quanto12_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void quanto12(double t, int jpwav, double* wavenm_p, double* qeo1d_p);

}  // namespace lfric::physics::uk
