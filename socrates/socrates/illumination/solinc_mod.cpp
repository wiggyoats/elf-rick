// solinc_mod (SOCRATES illumination): slope correction of the direct beam.
#include "physics/socrates/illumination/solinc_mod.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace lfric::physics::socrates {

void solinc(int n_profile, const double* cos_zenith_angle, const double* sol_azimuth, const double* slope_aspect,
            const double* slope_angle, double* orog_corr) {
  const double eps = std::numeric_limits<double>::epsilon();
  for (int l = 0; l < n_profile; ++l) {
    if (cos_zenith_angle[l] != 0.0 && slope_angle[l] != 0.0) {
      double oc = 1.0 + std::tan(std::acos(cos_zenith_angle[l])) * std::tan(slope_angle[l]) *
                            std::cos(sol_azimuth[l] - slope_aspect[l]);
      orog_corr[l] = std::max(oc, eps);
    } else {
      orog_corr[l] = 1.0;
    }
  }
}

}  // namespace lfric::physics::socrates
