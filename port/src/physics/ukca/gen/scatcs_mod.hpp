// scatcs_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void scatcs(int jpwav, double* scs_p, double* wavenm_p);

}  // namespace lfric::physics::uk
