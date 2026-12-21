#pragma once

#include "socrates/illumination/def_orbit.hpp"

namespace lfric::physics::socrates {

// socrates_illuminate: illuminate, with the optional arguments the LFRic illuminate kernel uses as pointers
// (null = absent). Only the stellar-position and stellar-angle parts; l_observer and the slope/shading
// orographic correction: slope, and shading by the horizon (one horizon layer).
struct IlluminateArgs {
  bool l_stellar_position = false, l_stellar_angle = false;
  bool l_slope = false, l_shading = false, has_slope_flags = false;
  int n_profile = 1;
  int i_elements = ip_elements_user, i_spin = ip_spin_user;
  int year = 0, day_of_year = 0;
  double second_of_day = 0.0, length_of_timestep = 0.0;
  double observer_lon = 0.0, observer_lat = 0.0;
  OrbitElements elements;  // the optional orbital elements passed to set_orbit
  const double* latitude = nullptr;
  const double* longitude = nullptr;
  double stellar_constant = 0.0;
  bool has_stellar_constant = false;
  double* sin_stellar_declination = nullptr;
  double* stellar_eqn_of_time = nullptr;
  double* cos_zenith_angle = nullptr;
  double* lit_fraction = nullptr;
  double* stellar_irradiance = nullptr;
  double* orographic_correction = nullptr;
  const double* slope_angle = nullptr;   // n_profile values (needed when l_slope or l_shading)
  const double* slope_aspect = nullptr;
  int n_horiz_ang = 0, n_horiz_layer = 0;  // with l_shading: horizon_angle holds n_horiz_ang * n_horiz_layer values per
  const double* horizon_angle = nullptr;   // column, horizon_aspect n_horiz_ang (the kernel's two multidata fields)
  const double* horizon_aspect = nullptr;
};

void illuminate(const IlluminateArgs& a);

}  // namespace lfric::physics::socrates
