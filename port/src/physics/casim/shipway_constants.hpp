// module shipway_constants (shipway_activation/shipway_constants.f90): constants and Dv_mean.
#pragma once
#include <cmath>

#include "physics/casim/mphys_constants.hpp"
#include "physics/fortran.hpp"
namespace lfric::physics::casim {
namespace shipway_constants {
constexpr double Ru = 8.314472, Mw = 0.18015e-1, zetasa = 0.8e-1, rhow = 1000., rho = 1;
constexpr double eps = 1.608, Rd = 287.05, Rv = 461.5, Dv = 0.226e-4, Lv = 0.2501e7, cp = 1005., ka = 0.243e-1;
inline double alpha_c = 0.05;
inline double Dp_big = 0.0, Dp_low = 0.0, delDp = 0.0;  // droplet size bounds (m), set by Dv_mean
}  // namespace shipway_constants
// Dv_mean (shipway_constants.f90): the mean diffusivity of water vapour over the droplet sizes
inline double dv_mean(double T, double alpha_c) {
  using namespace shipway_constants;
  Dp_big = 5.e-6;
  Dp_low = fmin2(0.207683 * frpow(alpha_c, -0.33048) * 1e-6, Dp_big - 1e-15);
  delDp = Dp_big - Dp_low;
  const double B = (2. * Dv / alpha_c) * std::sqrt(2 * mphys_constants::pi * Mw / (Ru * T));
  return Dv * (delDp - B * std::log((Dp_big + B) / (Dp_low + B))) / delDp;
}
}  // namespace lfric::physics::casim
