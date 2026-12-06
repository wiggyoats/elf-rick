// Mirror of jules_urban_mod (JULES): the MORUSES switches read by physiol. jules_physics_init_mod sets them
// only when l_urban2t is .true.; they stay .FALSE. otherwise.
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_urban_mod {

inline bool l_moruses_albedo = false, l_moruses_emissivity = false, l_moruses_rough = false,
            l_moruses_storage = false, l_moruses_storage_thin = false, l_urban2t = false;

inline void init(const lfric::NamelistFile& nml) {
  l_moruses_albedo = l_moruses_emissivity = l_moruses_rough = l_moruses_storage = l_moruses_storage_thin = false;
  l_urban2t = nml.get_logical("jules_surface", "l_urban2t", false);
  if (l_urban2t) {
    l_moruses_albedo = nml.get_logical("jules_urban", "l_moruses_albedo", false);
    l_moruses_emissivity = nml.get_logical("jules_urban", "l_moruses_emissivity", false);
    l_moruses_rough = nml.get_logical("jules_urban", "l_moruses_rough", false);
    l_moruses_storage = nml.get_logical("jules_urban", "l_moruses_storage", false);
    l_moruses_storage_thin = nml.get_logical("jules_urban", "l_moruses_storage_thin", false);
  }
}

}  // namespace lfric::physics::jules_urban_mod
