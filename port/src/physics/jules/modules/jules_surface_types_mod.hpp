// Mirror of jules_surface_types_mod (JULES): npft, nnvg, ntype (from jules_control_init_mod).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_surface_types_mod {

inline int npft = 0, nnvg = 0, ntype = 0;
inline int ice = 0, soil = 0;

// jules_control_init (surface == jules): npft, nnvg from the namelist, ntype = npft + nnvg.
inline void init(const lfric::NamelistFile& nml) {
  npft = nml.get_int("jules_surface_types", "npft");
  nnvg = nml.get_int("jules_surface_types", "nnvg");
  ntype = npft + nnvg;
  ice = nml.get_int("jules_surface_types", "ice");
  soil = nml.get_int("jules_surface_types", "soil");
}

}  // namespace lfric::physics::jules_surface_types_mod
