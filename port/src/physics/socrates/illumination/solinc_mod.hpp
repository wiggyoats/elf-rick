#pragma once

namespace lfric::physics::socrates {

// solinc_mod: solinc without horizon shading (slope correction only).
void solinc(int n_profile, const double* cos_zenith_angle, const double* sol_azimuth, const double* slope_aspect,
            const double* slope_angle, double* orog_corr);

}  // namespace lfric::physics::socrates
