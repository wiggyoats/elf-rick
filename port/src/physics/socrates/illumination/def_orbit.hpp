// def_orbit (SOCRATES): the orbit type and set_orbit, for the options ported so far
// (elements earth_fixed, spin earth_day). Other options throw.
#pragma once

#include <stdexcept>

namespace lfric::physics::socrates {

constexpr int ip_elements_user = 1, ip_elements_earth_fixed = 2, ip_elements_earth_secular_variation = 3;
constexpr int ip_spin_user = 1, ip_spin_earth_day = 2, ip_spin_fixed_sun = 3;
constexpr int ip_smart = 1, ip_mueller = 2;

struct StrOrbit {
  int i_elements = 0, i_spin = 0, i_eqt = 0;
  double observer_lon = 0.0, observer_lat = 0.0;
};

// set_orbit (only the elements/spin combinations ported)
inline StrOrbit set_orbit(int i_elements, int i_spin, double observer_lon, double observer_lat) {
  StrOrbit orbit;
  orbit.i_elements = i_elements;
  orbit.i_spin = i_spin;
  if (i_elements != ip_elements_earth_fixed)
    throw std::runtime_error("set_orbit: orbital elements other than earth_fixed not ported");
  orbit.i_eqt = ip_smart;
  if (i_spin != ip_spin_earth_day) throw std::runtime_error("set_orbit: spin other than earth_day not ported");
  orbit.observer_lon = observer_lon;
  orbit.observer_lat = observer_lat;
  return orbit;
}

}  // namespace lfric::physics::socrates
