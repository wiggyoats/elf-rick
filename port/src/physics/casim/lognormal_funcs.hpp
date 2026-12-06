// module lognormal_funcs (lognormal_funcs.f90)
#pragma once

#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// Mean radius of lognormal distribution given mass and number
double mntorm(double M, double N, double density, double sigma);
inline double MNtoRm(double M, double N, double density, double sigma) { return mntorm(M, N, density, sigma); }

}  // namespace lfric::physics::casim
