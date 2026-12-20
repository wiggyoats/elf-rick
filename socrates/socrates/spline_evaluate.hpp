// spline_evaluate (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void spline_evaluate(int& ierr, int n_data, double* x_p, double* y_p, double* y2_p, double x_point, double& y_point);

}  // namespace lfric::physics
