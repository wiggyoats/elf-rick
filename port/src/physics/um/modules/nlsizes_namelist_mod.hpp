// Mirror of nlsizes_namelist_mod (UM): bl_levels (from the blayer namelist).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::nlsizes_namelist_mod {

inline int bl_levels = 0;
inline int model_levels = 0;  // number_of_layers
inline constexpr int sm_levels = 4;  // set in jules_control_init_mod

inline void init_bl_levels(const lfric::NamelistFile& nml) { bl_levels = nml.get_int("blayer", "bl_levels"); }
inline void init_model_levels(const lfric::NamelistFile& nml) { model_levels = nml.get_int("extrusion", "number_of_layers"); }

}  // namespace lfric::physics::nlsizes_namelist_mod
