// solinc_mod (SOCRATES illumination): slope correction of the direct beam, with the shading by the surrounding terrain.
#include "socrates/illumination/solinc_mod.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace lfric::physics::socrates {

namespace {
// Fortran MODULO for reals: fmod, then the result takes the sign of p.
inline double fmodulo(double a, double p) {
  double r = std::fmod(a, p);
  if (r != 0.0 && ((r < 0.0) != (p < 0.0))) r += p;
  return r;
}
}  // namespace

void solinc(int n_profile, const double* cos_zenith_angle, const double* sol_azimuth, const double* slope_aspect,
            const double* slope_angle, double* orog_corr, bool l_shading, int n_horiz_ang, const double* horiz_aspect,
            const double* horiz_angle, const double* cosz_beg, const double* cosz_end) {
  const double eps = std::numeric_limits<double>::epsilon();
  const double pi = 3.14159265358979323846e+00;
  for (int l = 0; l < n_profile; ++l) {
    if (cos_zenith_angle[l] != 0.0 && slope_angle[l] != 0.0) {
      double oc = 1.0 + std::tan(std::acos(cos_zenith_angle[l])) * std::tan(slope_angle[l]) *
                            std::cos(sol_azimuth[l] - slope_aspect[l]);
      orog_corr[l] = std::max(oc, eps);
    } else {
      orog_corr[l] = 1.0;
    }
  }
  if (!l_shading) return;

  // cosine of the terrain horizon angle, interpolated to the direction of the sun between the two horizon directions
  // that bracket it (the smallest and the largest relative aspect)
  std::vector<double> cosz_hor(n_profile);
  std::vector<double> rel(n_horiz_ang);
  for (int l = 0; l < n_profile; ++l) {
    for (int k = 0; k < n_horiz_ang; ++k)
      rel[k] = fmodulo(horiz_aspect[k + std::size_t(l) * n_horiz_ang] - sol_azimuth[l], pi * 2.0);
    // minloc and maxloc (the first of equal values) over the elements that are >= 0
    int imin = -1, imax = -1;
    for (int k = 0; k < n_horiz_ang; ++k) {
      if (!(rel[k] >= 0.0)) continue;
      if (imin < 0 || rel[k] < rel[imin]) imin = k;
      if (imax < 0 || rel[k] > rel[imax]) imax = k;
    }
    const double* ang = horiz_angle + std::size_t(l) * n_horiz_ang;
    cosz_hor[l] = std::cos((ang[imin] * (pi * 2.0 - rel[imax]) + ang[imax] * rel[imin]) /
                           (pi * 2.0 - rel[imax] + rel[imin]));
  }

  // Adjust the orographic correction for times when the sun is below the horizon (the change of zenith angle is assumed to
  // be roughly linear over the timestep)
  for (int l = 0; l < n_profile; ++l) {
    if (cos_zenith_angle[l] == 0.0) continue;
    const double ch = cosz_hor[l], cb = cosz_beg[l], ce = cosz_end[l];
    if (ch > cb && ch > ce) {
      orog_corr[l] = eps;  // the sun is below the horizon
    } else if (ch > cb && ch < ce) {
      // the sun rises during the timestep
      const double lit_frac = (ce - ch) / (ce - cb);
      const double cosz_lit = (ce + ch) * 0.5;
      orog_corr[l] = lit_frac * (cosz_lit + std::sin(std::acos(cosz_lit)) * std::tan(slope_angle[l]) *
                                                std::cos(sol_azimuth[l] - slope_aspect[l])) /
                     cos_zenith_angle[l];
      orog_corr[l] = std::max(orog_corr[l], eps);
    } else if (ch < cb && ch > ce) {
      // the sun sets during the timestep
      const double lit_frac = (cb - ch) / (cb - ce);
      const double cosz_lit = (cb + ch) * 0.5;
      orog_corr[l] = lit_frac * (cosz_lit + std::sin(std::acos(cosz_lit)) * std::tan(slope_angle[l]) *
                                                std::cos(sol_azimuth[l] - slope_aspect[l])) /
                     cos_zenith_angle[l];
      orog_corr[l] = std::max(orog_corr[l], eps);
    }
  }
}

}  // namespace lfric::physics::socrates
