// tridiag-tridia4a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void tridiag(double* a_p, double* b_p, double* c_p, double* r_p, double* u_p, int n);

}  // namespace lfric::physics
