// Mirror of water_constants_mod (UM): the items set from driver_water_constants_mod.
#pragma once

namespace lfric::physics::water_constants_mod {

constexpr double tm = 273.15;                // t_freeze_h2o = zero_C_in_K
constexpr double lc = 2.501e6;               // latent_heat_h2o_condensation
constexpr double hcapv = 1850.0;             // heat_capacity_h2o_vapour
constexpr double rho_water = 1000.0;
constexpr double rhosea = 1026.0;            // density_h2o_sea         // density_h2o
constexpr double dpsidt = 114.3;             // jules_dpsidt
constexpr double tfs = 271.35;               // t_freeze_h2o_sea
constexpr double lf = 0.334e6;               // latent_heat_h2o_fusion
constexpr double hcapw = 4180.0;             // heat_capacity_h2o
constexpr double hcapi = 2100.0;             // heat_capacity_ice
constexpr double rho_ice = 917.0;            // density_ice

}  // namespace lfric::physics::water_constants_mod
