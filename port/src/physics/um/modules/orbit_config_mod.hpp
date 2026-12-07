// Mirror of orbit_config_mod (LFRic namelist module): the &orbit items used so far.
#pragma once

#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::orbit_config_mod {

inline std::string elements, spin;  // keys, e.g. earth_fixed / earth_day
inline double observer_lon = 0.0, observer_lat = 0.0;
inline double epoch = 0.0, eccentricity = 0.0, eccentricity_inc = 0.0, arg_periapsis = 0.0, arg_periapsis_inc = 0.0,
              obliquity = 0.0, obliquity_inc = 0.0, semimajor_axis = 0.0, semimajor_axis_inc = 0.0,
              mean_anomaly = 0.0, mean_anomaly_inc = 0.0, hour_angle = 0.0, hour_angle_inc = 0.0;

inline void init(const lfric::NamelistFile& nml) {
  elements = nml.get_string("orbit", "elements");
  spin = nml.get_string("orbit", "spin");
  observer_lon = nml.get_real("orbit", "observer_lon");
  observer_lat = nml.get_real("orbit", "observer_lat");
  // the orbital elements of elements = 'user' (read only for that option)
  if (elements == "user") {
    epoch = nml.get_real("orbit", "epoch");
    eccentricity = nml.get_real("orbit", "eccentricity");
    eccentricity_inc = nml.get_real("orbit", "eccentricity_inc");
    arg_periapsis = nml.get_real("orbit", "arg_periapsis");
    arg_periapsis_inc = nml.get_real("orbit", "arg_periapsis_inc");
    obliquity = nml.get_real("orbit", "obliquity");
    obliquity_inc = nml.get_real("orbit", "obliquity_inc");
    semimajor_axis = nml.get_real("orbit", "semimajor_axis");
    semimajor_axis_inc = nml.get_real("orbit", "semimajor_axis_inc");
    mean_anomaly = nml.get_real("orbit", "mean_anomaly");
    mean_anomaly_inc = nml.get_real("orbit", "mean_anomaly_inc");
    hour_angle = nml.get_real("orbit", "hour_angle");
  }
  if (spin == "user") hour_angle_inc = nml.get_real("orbit", "hour_angle_inc");
}

}  // namespace lfric::physics::orbit_config_mod
