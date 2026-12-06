// Mirror of jules_surface_types_mod (JULES): npft, nnvg, ntype (from jules_control_init_mod).
#pragma once

#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::jules_surface_types_mod {

inline int npft = 0, nnvg = 0, ntype = 0;
inline int ice = 0, soil = 0;
// elev_ice / elev_rock (elev_tile_max = 25) stay at imdi: LFRic does not set them (tilepts)
inline std::vector<int> elev_ice(25, -32768), elev_rock(25, -32768);

// jules_control_init (surface == jules): npft, nnvg from the namelist, ntype = npft + nnvg.
inline void init(const lfric::NamelistFile& nml) {
  npft = nml.get_int("jules_surface_types", "npft");
  nnvg = nml.get_int("jules_surface_types", "nnvg");
  ntype = npft + nnvg;
  ice = nml.get_int("jules_surface_types", "ice");
  soil = nml.get_int("jules_surface_types", "soil");
}


// Added for the albedo routines (jules_land_albedo, lw_rad_tile): further tile numbers, imdi when not set
// in the &jules_surface_types namelist.
inline int urban_canyon = -32768, urban_roof = -32768, lake = -32768, urban = -32768;
inline void init_albedo(const lfric::NamelistFile& nml) {
  const char* g = "jules_surface_types";
  if (nml.raw(g, "urban_canyon")) urban_canyon = nml.get_int(g, "urban_canyon");
  if (nml.raw(g, "urban_roof")) urban_roof = nml.get_int(g, "urban_roof");
  if (nml.raw(g, "lake")) lake = nml.get_int(g, "lake");
  if (nml.raw(g, "urban")) urban = nml.get_int(g, "urban");
}

}  // namespace lfric::physics::jules_surface_types_mod
