// lubksb_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void lubksb(double* a_p, int n, int np, int* indx_p, double* b_p);

}  // namespace lfric::physics::uk
