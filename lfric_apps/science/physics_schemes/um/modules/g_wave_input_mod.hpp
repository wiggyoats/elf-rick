// Mirror of g_wave_input_mod (UM): the USSP spectral gravity-wave drag settings that um_physics_init_mod sets
// from the &spectral_gwd namelist when spectral_gwd = 'um'.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::g_wave_input_mod {

constexpr double rmdi = -32768.0 * 32768.0;

inline double ussp_launch_factor = rmdi;
inline double cgw_scale_factor = rmdi;
inline double wavelstar = rmdi;
inline bool l_add_cgw = false;

// um_physics_init_mod (idempotent)
inline void init(const lfric::NamelistFile& nml) {
  if (nml.get_string("section_choice", "spectral_gwd") != "um")
    throw std::runtime_error("g_wave_input_mod: spectral_gwd other than um not ported");
  cgw_scale_factor = nml.get_real("spectral_gwd", "cgw_scale_factor");
  l_add_cgw = nml.get_logical("spectral_gwd", "add_cgw");
  ussp_launch_factor = nml.get_real("spectral_gwd", "ussp_launch_factor");
  wavelstar = nml.get_real("spectral_gwd", "wavelstar");
}

// Orographic drag items, set by um_physics_init_mod when orographic_drag == 'um'
inline int i_moist = -32768 * 32768;  // imdi
inline bool scale_aware = false;
inline double middle = rmdi;
inline double var = rmdi;

// um_physics_init_mod (idempotent): include_moisture dry / lowmoist / moist -> i_moist 0 / 1 / 2
inline void init_orographic(const lfric::NamelistFile& nml) {
  if (nml.get_string("section_choice", "orographic_drag") != "um")
    throw std::runtime_error("g_wave_input_mod: orographic_drag other than um not ported");
  scale_aware = false;
  middle = 0.42;
  var = 0.18;
  const std::string m = nml.get_string("orographic_drag", "include_moisture");
  if (m == "dry") i_moist = 0;
  else if (m == "lowmoist") i_moist = 1;
  else if (m == "moist") i_moist = 2;
  else throw std::runtime_error("g_wave_input_mod: include_moisture '" + m + "' unknown");
}

}  // namespace lfric::physics::g_wave_input_mod
