// Mirror of jules_sea_seaice_mod (JULES): nice, emis_sea, emis_sice.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_sea_seaice_mod {

inline int nice = 0;
inline double emis_sea = 1.0, emis_sice = 1.0;

// jules_control_init (nice) and jules_physics_init (emis_sea, emis_sice).
inline void init(const lfric::NamelistFile& nml) {
  nice = nml.get_int("jules_sea_seaice", "nice");
  emis_sea = nml.get_real("jules_sea_seaice", "emis_sea");
  emis_sice = nml.get_real("jules_sea_seaice", "emis_sice");
}

}  // namespace lfric::physics::jules_sea_seaice_mod
