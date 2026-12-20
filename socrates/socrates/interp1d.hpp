// interp1d (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

double interp1d(double* x_p, double* y_p, double xi, int n);

}  // namespace lfric::physics
