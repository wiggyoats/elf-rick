// Mirror of g_wave_input_mod (UM): the USSP spectral gravity-wave drag settings that um_physics_init_mod sets
// from the &spectral_gwd namelist when spectral_gwd = 'um'.
#pragma once

#include <stdexcept>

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

}  // namespace lfric::physics::g_wave_input_mod
