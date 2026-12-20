// Mirror of murk_inputs_mod (UM): the murk switches the LFRic port uses.
#pragma once

#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::murk_inputs_mod {

inline bool l_murk_advect = false;  // aerosol advection (the scavenging in the large-scale precipitation)

// um_physics_init: l_murk_advect = murk_prognostic, with the UM aerosol section and the murk switched on
inline void init(const lfric::NamelistFile& nml) {
  l_murk_advect = nml.get_string("section_choice", "aerosol", "none") == "um" && nml.get_logical("aerosol", "murk", false) &&
                  nml.get_logical("aerosol", "murk_prognostic", false);
}

}  // namespace lfric::physics::murk_inputs_mod
