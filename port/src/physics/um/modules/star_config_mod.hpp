// Mirror of star_config_mod (LFRic namelist module): the &star items used so far.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::star_config_mod {

inline double stellar_constant = 0.0;

inline void init(const lfric::NamelistFile& nml) { stellar_constant = nml.get_real("star", "stellar_constant"); }

}  // namespace lfric::physics::star_config_mod
