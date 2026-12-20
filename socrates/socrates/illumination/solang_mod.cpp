// solang_mod (SOCRATES illumination): zenith angle and lit fraction.
#include "physics/socrates/illumination/solang_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "infrastructure/constants.hpp"
#include "physics/fortran.hpp"

namespace lfric::physics::socrates {

namespace {
// Fortran MODULO for reals: fmod, then the result takes the sign of p.
inline double fmodulo(double a, double p) {
  double r = std::fmod(a, p);
  if (r != 0.0 && ((r < 0.0) != (p < 0.0))) r += p;
  return r;
}
}  // namespace

void solang(const StrOrbit& orbit, double t, double dt, double sindec, double eqt, const double* lat,
            const double* lon, int k, double* lit, double* cosz, double* sol_azimuth, double* cosz_beg, double* cosz_end) {
  const double pi = PI;
  const double seconds_per_day = 86400.0;
  const double twopi = 2.0 * pi;
  const double eps = std::numeric_limits<double>::epsilon();

  double delta_hour_angle = 0.0;
  if (orbit.i_spin == ip_spin_user) {
    delta_hour_angle = orbit.hour_angle_inc;
  } else if (orbit.i_spin == ip_spin_earth_day) {
    delta_hour_angle = twopi;
  }

  if (orbit.i_spin == ip_spin_fixed_sun) throw std::runtime_error("solang: spin fixed_sun not ported");

  if (std::fabs(delta_hour_angle) < eps) {
    // Planet is tidally locked: the longitude of the overhead sun varies only with the equation of time.
    const double dec = std::asin(sindec);
    for (int j = 0; j < k; ++j) {
      const double mean_omega = fmodulo(lon[j] + eqt - pi, twopi);
      cosz[j] = sindec * std::sin(lat[j]) + std::cos(dec) * std::cos(lat[j]) * std::cos(mean_omega);
      if (cosz[j] < eps) {
        cosz[j] = 0.0;
        lit[j] = 0.0;
      } else {
        lit[j] = 1.0;
      }
      if (cosz_beg) cosz_beg[j] = cosz[j];
      if (cosz_end) cosz_end[j] = cosz[j];
      if (sol_azimuth)
        sol_azimuth[j] = fmodulo(std::atan2(-std::cos(dec) * std::sin(mean_omega),
                                            std::cos(lat[j]) * sindec - std::sin(lat[j]) * std::cos(dec) * std::cos(mean_omega)),
                                 twopi);
    }
    return;
  }

  const double seconds_to_radians = delta_hour_angle / seconds_per_day;
  const double trad = t * seconds_to_radians - pi;
  const double dtrad = dt * seconds_to_radians;
  std::vector<double> mean_omega(k, 0.0), sinlat_v(k, 0.0);
  for (int j = 0; j < k; ++j) {
    double coshld = 0.0, hld = 0.0;
    double omega1, omega2, omegab, omegae, omegas;
    const double sinlat = std::sin(lat[j]);
    sinlat_v[j] = sinlat;
    const double sinsin = sindec * sinlat;
    const double coscos = std::sqrt((1.0 - fipow(sindec, 2)) * (1.0 - fipow(sinlat, 2)));
    if (sinsin < -coscos) {
      lit[j] = 0.0;
      cosz[j] = 0.0;
      if (cosz_beg) cosz_beg[j] = 0.0;
      if (cosz_end) cosz_end[j] = 0.0;
      mean_omega[j] = 0.0;
    } else {
      const double hat = lon[j] + trad + eqt;
      if (sinsin > coscos) {
        omega1 = hat;
        omega2 = hat + dtrad;
      } else {
        coshld = sinsin / coscos;
        hld = std::acos(-coshld);
        omegab = fmodulo(hat + hld, twopi);
        omegae = fmodulo(omegab + dtrad, twopi);
        omegas = 2.0 * hld;
        if (omegab <= omegas || omegab < omegae) {
          omega1 = omegab - hld;
        } else {
          omega1 = -hld;
        }
        if (omegae <= omegas) {
          omega2 = omegae - hld;
        } else {
          omega2 = omegas - hld;
        }
        if (omegae > omegab && omegab > omegas) omega2 = omega1;
      }
      double difsin = std::sin(omega2) - std::sin(omega1);
      double diftim = omega2 - omega1;
      mean_omega[j] = (omega1 + omega2) / 2.0;
      if (diftim < 0.0) {
        difsin = difsin + 2.0 * std::sqrt(1.0 - fipow(coshld, 2));
        diftim = diftim + 2.0 * hld;
        mean_omega[j] = mean_omega[j] + pi;
      }
      if (mean_omega[j] > pi) mean_omega[j] = mean_omega[j] - twopi;
      if (diftim == 0.0) {
        cosz[j] = 0.0;
        if (cosz_beg) cosz_beg[j] = 0.0;
        if (cosz_end) cosz_end[j] = 0.0;
        lit[j] = 0.0;
      } else {
        cosz[j] = fmin2(fmax2(difsin * coscos / diftim + sinsin, 0.0), 1.0);
        if (cosz_beg) cosz_beg[j] = coscos * std::cos(omega1) + sinsin;
        if (cosz_end) cosz_end[j] = coscos * std::cos(omega2) + sinsin;
        lit[j] = diftim / dtrad;
      }
    }
  }
  if (sol_azimuth) {
    const double dec = std::asin(sindec);
    for (int j = 0; j < k; ++j)
      sol_azimuth[j] = fmodulo(std::atan2(-std::cos(dec) * std::sin(mean_omega[j]),
                                          std::cos(lat[j]) * sindec -
                                              sinlat_v[j] * std::cos(dec) * std::cos(mean_omega[j])),
                               twopi);
  }
}

}  // namespace lfric::physics::socrates
