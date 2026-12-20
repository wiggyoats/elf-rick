// Mirror of surface_config_mod (LFRic): the emissivity methods (surface namelist).
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::surface_config_mod {

constexpr int emis_method_sea_feldman = 629100842, emis_method_sea_fixed = 221108581,
              emis_method_sea_iremis = 1500759028, emis_method_soil_feldman_desert = 836706253,
              emis_method_soil_fixed = 1101800770;
inline int emis_method_sea = -1, emis_method_soil = -1;

inline void init_emis(const lfric::NamelistFile& nml) {
  const std::string s = nml.get_string("surface", "emis_method_sea");
  if (s == "fixed") emis_method_sea = emis_method_sea_fixed;
  else if (s == "feldman") emis_method_sea = emis_method_sea_feldman;
  else if (s == "iremis") emis_method_sea = emis_method_sea_iremis;
  else throw std::runtime_error("surface_config_mod: emis_method_sea " + s + " unknown");
  const std::string t = nml.get_string("surface", "emis_method_soil");
  if (t == "fixed") emis_method_soil = emis_method_soil_fixed;
  else if (t == "feldman_desert") emis_method_soil = emis_method_soil_feldman_desert;
  else throw std::runtime_error("surface_config_mod: emis_method_soil " + t + " unknown");
}

}  // namespace lfric::physics::surface_config_mod
