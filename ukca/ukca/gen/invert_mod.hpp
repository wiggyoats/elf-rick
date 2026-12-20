// invert_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void invert(double* a_p, double* ainv_p, double* acopy_p, int* indx_p, int np);

}  // namespace lfric::physics::uk
