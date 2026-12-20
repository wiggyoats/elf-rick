// Mirror of extrusion_config_mod (LFRic namelist module): planet_radius so far.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::extrusion_config_mod {

inline double planet_radius = 0.0;
inline int number_of_layers = 0;

inline void init_planet_radius(const lfric::NamelistFile& nml) { planet_radius = nml.get_real("extrusion", "planet_radius"); }

}  // namespace lfric::physics::extrusion_config_mod
