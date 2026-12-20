// Mirror of timestep_mod (UM): timestep (set from the timestepping namelist's dt).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::timestep_mod {

inline double timestep = 0.0;
inline double recip_timestep = 0.0;  // um_clock_init_mod: 1 / timestep

inline void init(const lfric::NamelistFile& nml) {
  timestep = nml.get_real("timestepping", "dt");
  recip_timestep = 1.0 / timestep;
}

}  // namespace lfric::physics::timestep_mod
