#pragma once

namespace lfric::physics::socrates {

// solinc_mod: solinc, the slope correction of the direct beam. With l_shading the horizon (the terrain that shades the sun)
// is included: horiz_aspect(n_horiz_ang, n_profile) and horiz_angle(n_horiz_layer = 1, n_horiz_ang, n_profile) are laid
// out as Fortran arrays (the first index fastest), and cosz_beg and cosz_end are the cosines of the solar zenith angle at the
// beginning and end of the timestep. Only a single horizon layer is ported (the LFRic kernel's n_horiz_layer is 1 in
// every configuration).
void solinc(int n_profile, const double* cos_zenith_angle, const double* sol_azimuth, const double* slope_aspect,
            const double* slope_angle, double* orog_corr, bool l_shading = false, int n_horiz_ang = 0,
            const double* horiz_aspect = nullptr, const double* horiz_angle = nullptr, const double* cosz_beg = nullptr,
            const double* cosz_end = nullptr);

}  // namespace lfric::physics::socrates
