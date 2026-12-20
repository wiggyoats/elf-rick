// Mirror of timestep_mod (UM): timestep (set from the timestepping namelist's dt).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::timestep_mod {

extern double timestep;  // (host_module_variables.cpp: JULES declares it in its host interface)
inline double recip_timestep = 0.0;  // um_clock_init_mod: 1 / timestep

inline void init(const lfric::NamelistFile& nml) {
  timestep = nml.get_real("timestepping", "dt");
  recip_timestep = 1.0 / timestep;
}

}  // namespace lfric::physics::timestep_mod
