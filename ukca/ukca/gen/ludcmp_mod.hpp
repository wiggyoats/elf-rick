// ludcmp_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ludcmp(double* a_p, int n, int np, int* indx_p, double& d);

}  // namespace lfric::physics::uk
