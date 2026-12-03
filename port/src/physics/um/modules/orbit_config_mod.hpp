// Mirror of orbit_config_mod (LFRic namelist module): the &orbit items used so far.
#pragma once

#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::orbit_config_mod {

inline std::string elements, spin;  // keys, e.g. earth_fixed / earth_day
inline double observer_lon = 0.0, observer_lat = 0.0;

inline void init(const lfric::NamelistFile& nml) {
  elements = nml.get_string("orbit", "elements");
  spin = nml.get_string("orbit", "spin");
  observer_lon = nml.get_real("orbit", "observer_lon");
  observer_lat = nml.get_real("orbit", "observer_lat");
}

}  // namespace lfric::physics::orbit_config_mod
