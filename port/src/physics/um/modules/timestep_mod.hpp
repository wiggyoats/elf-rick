// Mirror of timestep_mod (UM): timestep (set from the timestepping namelist's dt).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::timestep_mod {

inline double timestep = 0.0;

inline void init(const lfric::NamelistFile& nml) { timestep = nml.get_real("timestepping", "dt"); }

}  // namespace lfric::physics::timestep_mod
