// module shipway_constants (constants only; Dv_mean is only used by the Shipway activation, which is not ported).
#pragma once
#include <stdexcept>
namespace lfric::physics::casim {
namespace shipway_constants {
constexpr double Ru = 8.314472, Mw = 0.18015e-1, zetasa = 0.8e-1, rhow = 1000., rho = 1;
constexpr double eps = 1.608, Rd = 287.05, Rv = 461.5, Dv = 0.226e-4, Lv = 0.2501e7, cp = 1005., ka = 0.243e-1;
inline double alpha_c = 0.05;
}  // namespace shipway_constants
inline double dv_mean(double, double) { throw std::runtime_error("dv_mean: Shipway activation not ported"); }
}  // namespace lfric::physics::casim
