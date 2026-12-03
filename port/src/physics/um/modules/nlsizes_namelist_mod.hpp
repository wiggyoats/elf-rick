// Mirror of nlsizes_namelist_mod (UM): bl_levels (from the blayer namelist).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::nlsizes_namelist_mod {

inline int bl_levels = 0;
inline constexpr int sm_levels = 4;  // set in jules_control_init_mod

inline void init_bl_levels(const lfric::NamelistFile& nml) { bl_levels = nml.get_int("blayer", "bl_levels"); }

}  // namespace lfric::physics::nlsizes_namelist_mod
