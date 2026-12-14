// Mirror of cosp_config_mod (LFRic namelist module): the &cosp items used so far.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::cosp_config_mod {

inline bool l_cosp = false;
inline int n_cosp_step = 1;
inline int n_subcol_gen = 0;  // cloud subcolumns COSP generates (the &cosp item; set when l_cosp)

inline void init(const lfric::NamelistFile& nml) { l_cosp = nml.get_logical("cosp", "l_cosp", false);
  if (l_cosp) {
    n_cosp_step = nml.get_int("cosp", "n_cosp_step");
    n_subcol_gen = nml.get_int("cosp", "n_subcol_gen");
  }
}

}  // namespace lfric::physics::cosp_config_mod
