// solpos_mod (SOCRATES illumination): position of the sun for the earth_fixed orbit.
#include "physics/socrates/illumination/solpos_mod.hpp"

#include <cmath>
#include <stdexcept>

#include "infrastructure/constants.hpp"
#include "physics/fortran.hpp"
#include "physics/socrates/illumination/orbprm_mod.hpp"

namespace lfric::physics::socrates {

void solpos(const StrOrbit& orbit, int year, int day, double seconds, double timestep, double& sindec,
            double& eqt, double& scs, bool l_observer, bool l_calendar_360) {
  double e, gamph, oblq, m, v, y, ha = 0.0, day_number = 0.0;
  constexpr double twopi = 2.0 * PI;
  constexpr double jd1 = 1721425.5;
  auto fmodulo = [](double a, double p) {
    double r = std::fmod(a, p);
    if (r != 0.0 && ((r < 0.0) != (p < 0.0))) r += p;
    return r;
  };
  if (l_observer) throw std::runtime_error("solpos: observer not ported");

  if (orbit.i_elements == ip_elements_user) {
    const double day_number_at_midnight =
        jd1 + double(365 * (year - 1) + (year - 1) / 4 - (year - 1) / 100 + (year - 1) / 400) + double(day) - 1.0 -
        orbit.epoch;
    day_number = day_number_at_midnight + (seconds + timestep / 2.0) / 86400.0;
    m = orbit.mean_anomaly + orbit.mean_anomaly_inc * day_number;
    e = orbit.eccentricity + orbit.eccentricity_inc * day_number;
    oblq = orbit.obliquity + orbit.obliquity_inc * day_number;
    gamph = PI - (orbit.arg_periapsis + orbit.arg_periapsis_inc * day_number);
    if (orbit.i_spin == ip_spin_user) ha = orbit.hour_angle + orbit.hour_angle_inc * day_number_at_midnight;
    else if (orbit.i_spin == ip_spin_earth_day) ha = orbit.hour_angle + twopi * day_number_at_midnight;
  } else if (orbit.i_elements == ip_elements_earth_fixed) {
    orbprm(day, year, false, l_calendar_360, e, gamph, oblq, m);
  } else {
    throw std::runtime_error("solpos: orbital elements other than earth_fixed not ported");
  }

  const double e1 = e * (2.0 - 0.25 * e * e);
  const double e2 = 1.25 * e * e;
  const double e3 = e * e * e * 13.0 / 12.0;
  v = m + e1 * std::sin(m) + e2 * std::sin(2.0 * m) + e3 * std::sin(3.0 * m);

  const double e4 = fipow(1.0 / (1.0 - e * e), 2);
  scs = e4 * fipow(1.0 + e * std::cos(v), 2);

  if (orbit.i_elements == ip_elements_user)
    scs = scs / fipow(orbit.semimajor_axis + orbit.semimajor_axis_inc * day_number, 2);

  sindec = std::sin(oblq) * std::sin(v - gamph);

  if (orbit.i_eqt == ip_smart) {
    y = fipow(std::tan(0.5 * oblq), 2);
    eqt = y * std::sin(2.0 * (m - gamph)) - 2.0 * e * std::sin(m) +
          4.0 * e * y * std::sin(m) * std::cos(2.0 * (m - gamph)) - 0.5 * y * y * std::sin(4.0 * (m - gamph)) -
          e2 * std::sin(2.0 * m);
  } else if (orbit.i_eqt == ip_mueller) {
    y = fipow(std::tan(0.5 * oblq), 2);
    const double y2 = y * y;
    const double e2m = e * e;
    const double p = 0.5 * PI - gamph;
    eqt = -y * (1.0 - 4.0 * e2m) * std::sin(2.0 * (m + p)) - 2.0 * e * std::sin(m) +
          2.0 * e * y * std::sin(m + 2.0 * p) - 2.0 * e * y * std::sin(3.0 * m + 2.0 * p) -
          0.5 * y2 * std::sin(4.0 * (m + p)) - 1.25 * e2m * std::sin(2.0 * m) +
          2.0 * e * y2 * std::sin(3.0 * m + 4.0 * p) - 2.0 * e * y2 * std::sin(5.0 * m + 4.0 * p) -
          3.25 * e2m * y * std::sin(4.0 * m + 2.0 * p) - y2 * y * std::sin(6.0 * (m + p)) / 3.0;
  } else {
    eqt = 0.0;
  }
  if (orbit.i_elements == ip_elements_user) eqt = eqt + fmodulo(ha + PI, twopi);
}

}  // namespace lfric::physics::socrates
