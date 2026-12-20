// Mirror of ideal_surface_config_mod (LFRic namelist module): the &ideal_surface items.
#pragma once

#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::ideal_surface_config_mod {

inline std::vector<double> canopy_height, leaf_area_index, n_snow_layers, snow_depth, snow_layer_ice_mass,
    snow_layer_temp, snow_layer_thickness, soil_moisture, soil_temperature, surf_tile_fracs, surf_tile_temps,
    tile_snow_mass;

inline void init(const lfric::NamelistFile& nml) {
  auto g = [&](const char* k) { return nml.get_real_list("ideal_surface", k); };
  canopy_height = g("canopy_height");
  leaf_area_index = g("leaf_area_index");
  n_snow_layers = g("n_snow_layers");
  snow_depth = g("snow_depth");
  snow_layer_ice_mass = g("snow_layer_ice_mass");
  snow_layer_temp = g("snow_layer_temp");
  snow_layer_thickness = g("snow_layer_thickness");
  soil_moisture = g("soil_moisture");
  soil_temperature = g("soil_temperature");
  surf_tile_fracs = g("surf_tile_fracs");
  surf_tile_temps = g("surf_tile_temps");
  tile_snow_mass = g("tile_snow_mass");
}

}  // namespace lfric::physics::ideal_surface_config_mod
