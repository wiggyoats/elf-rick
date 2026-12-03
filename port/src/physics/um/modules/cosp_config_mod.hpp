// Mirror of cosp_config_mod (LFRic namelist module): the &cosp items used so far.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cosp_config_mod {

inline bool l_cosp = false;

inline void init(const lfric::NamelistFile& nml) { l_cosp = nml.get_logical("cosp", "l_cosp", false); }

}  // namespace lfric::physics::cosp_config_mod
