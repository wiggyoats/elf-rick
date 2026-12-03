// Mirror of jules_radiation_mod (JULES): the sea-albedo items used by jules_ssi_albedo.
// jules_physics_init_mod sets them from the &jules_radiation namelist (l_spec_sea_alb is hard-wired .true.).
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_radiation_mod {

inline int i_sea_alb_method = -1;  // emdi until set
inline bool l_spec_sea_alb = false, l_sea_alb_var_chl = false, l_albedo_obs = false;
inline double fixed_sea_albedo = -1073741824.0;  // rmdi

// jules_physics_init_mod, the jules_radiation part (idempotent). Options not ported throw.
inline void init(const lfric::NamelistFile& nml) {
  const std::string m = nml.get_string("jules_radiation", "i_sea_alb_method");
  if (m == "barker") i_sea_alb_method = 2;
  else if (m == "jin") i_sea_alb_method = 3;
  else if (m == "fixed") i_sea_alb_method = 4;
  else throw std::runtime_error("jules_radiation_mod: i_sea_alb_method " + m + " not ported");
  if (nml.raw("jules_radiation", "fixed_sea_albedo")) fixed_sea_albedo = nml.get_real("jules_radiation", "fixed_sea_albedo");
  l_albedo_obs = nml.get_logical("jules_radiation", "l_albedo_obs");
  l_sea_alb_var_chl = nml.get_logical("jules_radiation", "l_sea_alb_var_chl");
  l_spec_sea_alb = true;
}

}  // namespace lfric::physics::jules_radiation_mod
