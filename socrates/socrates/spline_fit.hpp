// spline_fit (SOCRATES)
#pragma once

#include <string>

#include "socrates/fio.hpp"

namespace lfric::physics {

void spline_fit(int n_data, double* x_p, double* y_p, double* y2_p);

}  // namespace lfric::physics
