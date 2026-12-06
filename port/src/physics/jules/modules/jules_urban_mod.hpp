// Mirror of jules_urban_mod (JULES): the MORUSES switches read by physiol. jules_physics_init_mod sets them
// only when l_urban2t is .true.; they stay .FALSE. otherwise.
#pragma once

#include <stdexcept>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_urban_mod {

inline bool l_moruses_albedo = false, l_moruses_emissivity = false, l_moruses_rough = false,
            l_moruses_storage = false, l_moruses_storage_thin = false, l_urban2t = false, l_moruses = false;

// anthropogenic heat (jules_surface and jules_urban namelists); only the "dukes" option is ported
inline bool l_anthrop_heat_src = false, l_anthrop_heat_use_wrr = false;
inline bool anthrop_heat_flanner = false;
inline double anthrop_heat_scale = -32768.0 * 32768.0;
inline void init(const lfric::NamelistFile& nml) {
  l_anthrop_heat_src = nml.get_logical("jules_surface", "l_anthrop_heat_src", false);
  l_anthrop_heat_use_wrr = nml.get_logical("jules_surface", "l_anthrop_heat_use_wrr", false);
  anthrop_heat_flanner = nml.raw("jules_surface", "anthrop_heat_option") &&
                         nml.get_string("jules_surface", "anthrop_heat_option") == "flanner";
  if (nml.raw("jules_urban", "anthrop_heat_scale")) anthrop_heat_scale = nml.get_real("jules_urban", "anthrop_heat_scale");
  l_moruses_albedo = l_moruses_emissivity = l_moruses_rough = l_moruses_storage = l_moruses_storage_thin = false;
  l_moruses = false;
  l_urban2t = nml.get_logical("jules_surface", "l_urban2t", false);
  if (l_urban2t) {
    l_moruses_albedo = nml.get_logical("jules_urban", "l_moruses_albedo", false);
    l_moruses_emissivity = nml.get_logical("jules_urban", "l_moruses_emissivity", false);
    l_moruses_rough = nml.get_logical("jules_urban", "l_moruses_rough", false);
    l_moruses_storage = nml.get_logical("jules_urban", "l_moruses_storage", false);
    l_moruses_storage_thin = nml.get_logical("jules_urban", "l_moruses_storage_thin", false);
    if (nml.get_logical("jules_urban", "l_moruses_macdonald", false) ||
        nml.get_logical("jules_urban", "l_urban_empirical", false))
      throw std::runtime_error("jules_urban_mod: l_moruses_macdonald / l_urban_empirical not ported");
  }
  l_moruses = l_moruses_albedo || l_moruses_emissivity || l_moruses_rough || l_moruses_storage;
}

}  // namespace lfric::physics::jules_urban_mod
