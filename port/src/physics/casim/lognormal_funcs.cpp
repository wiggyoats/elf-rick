// module lognormal_funcs (lognormal_funcs.f90)
#include "physics/casim/lognormal_funcs.hpp"

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

// MNtoRm (lognormal_funcs.f90)
double mntorm(double M, double N, double density, double sigma) {
  using mphys_constants::pi;
  using thresholds::aeromass_small;
  using thresholds::aeronumber_small;

  if (std::fabs(N) < aeronumber_small || std::fabs(M) < aeromass_small) {
    return 0.0;
  }
  return frpow(3.0 * M * std::exp(-4.5 * fipow(std::log(sigma), 2)) / (4.0 * N * pi * density), 1.0 / 3.0);
}

}  // namespace lfric::physics::casim
