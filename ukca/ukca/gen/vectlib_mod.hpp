// vectlib_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void cubrt_v(int n, double* x_p, double* y_p);
void log_v(int& n, double* x_p, double* y_p);
void exp_v(int& n, double* x_p, double* y_p);
void oneover_v(int& n, double* x_p, double* y_p);
void powr_v(int& n, double* x_p, double& power, double* z_p);

}  // namespace lfric::physics::uk
