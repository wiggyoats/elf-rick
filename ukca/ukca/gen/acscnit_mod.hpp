// acscnit_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void acscnit(double temp, double* wavenm_p, double* acnita_p, double* acnitb_p);

}  // namespace lfric::physics::uk
