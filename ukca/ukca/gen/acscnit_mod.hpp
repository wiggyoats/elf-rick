// acscnit_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acscnit(double temp, double* wavenm_p, double* acnita_p, double* acnitb_p);

}  // namespace lfric::physics::uk
