// def_orbit (SOCRATES): the orbit type and set_orbit, for the options ported so far
// (elements user / earth_fixed, spin earth_day / user). Other options throw.
#pragma once

#include <optional>
#include <stdexcept>

namespace lfric::physics::socrates {

constexpr int ip_elements_user = 1, ip_elements_earth_fixed = 2, ip_elements_earth_secular_variation = 3;
constexpr int ip_spin_user = 1, ip_spin_earth_day = 2, ip_spin_fixed_sun = 3;
constexpr int ip_smart = 1, ip_mueller = 2;

struct StrOrbit {
  int i_elements = 0, i_spin = 0, i_eqt = 0;
  double epoch = 0.0, eccentricity = 0.0, eccentricity_inc = 0.0, arg_periapsis = 0.0, arg_periapsis_inc = 0.0;
  double obliquity = 0.0, obliquity_inc = 0.0, semimajor_axis = 0.0, semimajor_axis_inc = 0.0;
  double mean_anomaly = 0.0, mean_anomaly_inc = 0.0, hour_angle = 0.0, hour_angle_inc = 0.0;
  double observer_lon = 0.0, observer_lat = 0.0;
};

// The optional orbital arguments of set_orbit (absent = unset)
struct OrbitElements {
  std::optional<double> epoch, eccentricity, eccentricity_inc, arg_periapsis, arg_periapsis_inc, obliquity,
      obliquity_inc, semimajor_axis, semimajor_axis_inc, mean_anomaly, mean_anomaly_inc, hour_angle, hour_angle_inc;
};

// set_orbit (only the elements/spin combinations ported)
inline StrOrbit set_orbit(int i_elements, int i_spin, double observer_lon, double observer_lat,
                          const OrbitElements& el = OrbitElements()) {
  StrOrbit orbit;
  orbit.i_elements = i_elements;
  orbit.i_spin = i_spin;
  constexpr double zero_element = 0.0;
  switch (orbit.i_elements) {
    case ip_elements_user:
      orbit.i_eqt = ip_mueller;
      orbit.epoch = el.epoch.value_or(2451545.0);  // default_epoch (J2000)
      orbit.eccentricity = el.eccentricity.value_or(zero_element);
      orbit.eccentricity_inc = el.eccentricity_inc.value_or(zero_element);
      orbit.arg_periapsis = el.arg_periapsis.value_or(zero_element);
      orbit.arg_periapsis_inc = el.arg_periapsis_inc.value_or(zero_element);
      orbit.obliquity = el.obliquity.value_or(zero_element);
      orbit.obliquity_inc = el.obliquity_inc.value_or(zero_element);
      orbit.semimajor_axis = el.semimajor_axis.value_or(1.0);  // default_a
      orbit.semimajor_axis_inc = el.semimajor_axis_inc.value_or(zero_element);
      orbit.mean_anomaly = el.mean_anomaly.value_or(zero_element);
      orbit.mean_anomaly_inc = el.mean_anomaly_inc.value_or(zero_element);
      orbit.hour_angle = el.hour_angle.value_or(zero_element);
      break;
    case ip_elements_earth_fixed:
      orbit.i_eqt = ip_smart;
      break;
    default:
      throw std::runtime_error("set_orbit: orbital elements earth_secular_variation not ported");
  }
  switch (orbit.i_spin) {
    case ip_spin_user:
      orbit.hour_angle_inc = el.hour_angle_inc.value_or(zero_element);
      break;
    case ip_spin_earth_day:
      break;
    default:
      throw std::runtime_error("set_orbit: spin fixed_sun not ported");
  }
  orbit.observer_lon = observer_lon;
  orbit.observer_lat = observer_lat;
  return orbit;
}

}  // namespace lfric::physics::socrates
