// Mirror of mphys_bypass_mod (UM): l_crystals, l_ref_diag, mphys_mod_top.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::mphys_bypass_mod {

inline bool l_crystals = false;
inline bool l_ref_diag = false;
inline double mphys_mod_top = 0.0;  // domain_height (um_physics_init_mod)

inline void init(const lfric::NamelistFile& nml) { mphys_mod_top = nml.get_real("extrusion", "domain_height"); }

}  // namespace lfric::physics::mphys_bypass_mod
