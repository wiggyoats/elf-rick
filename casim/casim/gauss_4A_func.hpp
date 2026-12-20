// module gauss_casim_micro (gauss_4A_func.f90). Optional dummies are pointers.
#pragma once

#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim::gauss_casim_micro {

constexpr int maxq = 5;
constexpr int nbins_a = 50;
inline A1<double> gaussfunc_save(1, maxq, 0.0);  // max 5 values - only used with 2m schemes
inline A2<double> gaussfunc_save_2d(1, nbins_a, 1, maxq, 0.0);
inline A2<lg> l_save_2d(1, nbins_a, 1, maxq, lg(0));

}  // namespace lfric::physics::casim::gauss_casim_micro

namespace lfric::physics::casim {

// a and b are only required if initialising (both present)
void gaussfunclookup(int iq, double& gauss_value, const double* a = nullptr, const double* b = nullptr);
void gaussfunclookup_2d(int iq, double& gauss_value, double a, double b);
double gauss_casim_func(double a, double b);

}  // namespace lfric::physics::casim
