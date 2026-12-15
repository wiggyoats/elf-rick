// acsbrcl_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsbrcl(double temp, int jpwav, double* wavenm_p, double* abrcl_p);

}  // namespace lfric::physics::uk
