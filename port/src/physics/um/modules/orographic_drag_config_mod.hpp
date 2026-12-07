// Mirror of orographic_drag_config_mod (LFRic): the &orographic_drag namelist items the kernel uses.
#pragma once

#include <stdexcept>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::orographic_drag_config_mod {

inline double cd_flow_blocking = 0.0, gwd_scaling = 0.0, fr_crit_gwd = 0.0, fr_sat_gwd = 0.0;
inline double mountain_height_scaling = 0.0;
inline bool orographic_gwd_heating = false, orographic_blocking_heating = false, vertical_smoothing = false;

inline void init(const lfric::NamelistFile& nml) {
  cd_flow_blocking = nml.get_real("orographic_drag", "cd_flow_blocking");
  gwd_scaling = nml.get_real("orographic_drag", "gwd_scaling");
  fr_crit_gwd = nml.get_real("orographic_drag", "fr_crit_gwd");
  fr_sat_gwd = nml.get_real("orographic_drag", "fr_sat_gwd");
  mountain_height_scaling = nml.get_real("orographic_drag", "mountain_height_scaling");
  orographic_gwd_heating = nml.get_logical("orographic_drag", "orographic_gwd_heating");
  orographic_blocking_heating = nml.get_logical("orographic_drag", "orographic_blocking_heating");
  vertical_smoothing = nml.get_logical("orographic_drag", "vertical_smoothing");
}

}  // namespace lfric::physics::orographic_drag_config_mod
