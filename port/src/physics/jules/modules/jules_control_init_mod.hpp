// Mirror of jules_control_init_mod (LFRic): the tile counts (surface == jules).
#pragma once

#include "infrastructure/namelist.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"

namespace lfric::physics::jules_control_init_mod {

constexpr int n_sea_tile = 1;
inline int n_land_tile = 0, n_sea_ice_tile = 0, n_ssi_tile = 0, n_surf_tile = 0, first_sea_tile = 0,
           first_sea_ice_tile = 0;

// jules_control_init (idempotent); also sets the dependent JULES modules.
inline void init(const lfric::NamelistFile& nml) {
  if (nml.get_string("section_choice", "surface") == "jules") {
    jules_surface_types_mod::init(nml);
    jules_sea_seaice_mod::init(nml);
  } else {
    // No surface scheme: only the single placeholder type and ice category are set.
    jules_surface_types_mod::npft = 1;
    jules_surface_types_mod::ntype = 1;
    jules_sea_seaice_mod::nice = 1;
  }
  n_land_tile = jules_surface_types_mod::ntype;
  n_sea_ice_tile = jules_sea_seaice_mod::nice;
  n_ssi_tile = n_sea_tile + n_sea_ice_tile;
  n_surf_tile = n_land_tile + n_ssi_tile;
  first_sea_tile = n_land_tile + 1;
  first_sea_ice_tile = n_land_tile + n_sea_tile + 1;
}

}  // namespace lfric::physics::jules_control_init_mod
