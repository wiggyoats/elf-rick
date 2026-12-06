// Mirror of c_kappai_mod (JULES): kappa_seasurf (set from the jules_sea_seaice namelist) and dzsea.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::c_kappai_mod {

inline double kappa_seasurf = 0.31;
constexpr double dzsea = 1.0;
constexpr double ai = 4.8e-6;  // c_sicehc

inline void init(const lfric::NamelistFile& nml) { kappa_seasurf = nml.get_real("jules_sea_seaice", "kappa_seasurf"); }

}  // namespace lfric::physics::c_kappai_mod
