// Host interface: the UM water constants JULES reads (water_constants_mod), as copies; lfric_apps checks at compile
// time that each equals the UM's (host_module_variables.cpp).
#pragma once

namespace lfric::physics::jules_host::water_constants_mod {
inline constexpr double tm = 273.15;                // t_freeze_h2o = zero_C_in_K
inline constexpr double lc = 2.501e6;               // latent_heat_h2o_condensation
inline constexpr double rho_water = 1000.0;
inline constexpr double dpsidt = 114.3;             // jules_dpsidt
inline constexpr double tfs = 271.35;               // t_freeze_h2o_sea
inline constexpr double lf = 0.334e6;               // latent_heat_h2o_fusion
inline constexpr double hcapw = 4180.0;             // heat_capacity_h2o
inline constexpr double hcapi = 2100.0;             // heat_capacity_ice
inline constexpr double rho_ice = 917.0;            // density_ice
}  // namespace lfric::physics::jules_host::water_constants_mod
