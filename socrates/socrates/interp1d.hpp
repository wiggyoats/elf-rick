// interp1d (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"

namespace lfric::physics {

double interp1d(double* x_p, double* y_p, double xi, int n);

}  // namespace lfric::physics
