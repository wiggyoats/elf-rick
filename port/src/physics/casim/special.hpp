// module special (special.f90): gamma function (lookup table), erfc, erfinv.
// `use special, only: pi, Gammafunc, casim_erfc, erfinv`: pi is special::pi (= mphys_constants::pi);
// the generic Gammafunc is gammalookup (also callable as gammafunc / Gammafunc / GammaFunc).
#pragma once

#include "physics/casim/casim_common.hpp"
#include "physics/casim/mphys_constants.hpp"

namespace lfric::physics::casim::special {

using mphys_constants::pi;

constexpr double euler = 0.57721566;

inline A1<double> gammalookup_arg;
inline A1<double> gammalookup_val;
inline double gammalookup_xmin = 0.0, gammalookup_xmax = 0.0, gammalookup_dx = 0.0;
inline bool l_gammalookup_set = false;

}  // namespace lfric::physics::casim::special

namespace lfric::physics::casim {

void set_gammalookup(double xmin, double xmax, double dx);
double gammalookup(double x);
double gammafunc1(double x);
double erfg(double x, int c);
double casim_erfc(double x);
double erfinv1(double x);
double erfinv2(double x);
double erfinv3(double x, const double* tol = nullptr);

// generic interface erfinv -> erfinv1; generic interface Gammafunc -> gammalookup
inline double erfinv(double x) { return erfinv1(x); }
inline double gammafunc(double x) { return gammalookup(x); }
inline double Gammafunc(double x) { return gammalookup(x); }
inline double GammaFunc(double x) { return gammalookup(x); }

}  // namespace lfric::physics::casim
