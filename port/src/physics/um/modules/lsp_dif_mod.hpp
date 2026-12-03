// Mirror of lsp_dif_mod (UM): the parameters used so far.
#pragma once

namespace lfric::physics::lsp_dif_mod {

constexpr double air_density0 = 1.0;           // kg m-3
constexpr double air_viscosity0 = 1.717e-5;    // kg m-1 s-1
constexpr double air_pressure0 = 1.0e5;        // Pa
constexpr double air_conductivity0 = 2.40e-2;  // J m-1 s-1 K-1
constexpr double air_diffusivity0 = 2.21e-5;   // m2 s-1
constexpr double tcor1 = 393.0;
constexpr double tcor2 = 120.0;
constexpr double cpwr = 1.5;
// set by lspcon
inline double apb1 = 0.0, apb2 = 0.0, apb3 = 0.0, apb4 = 0.0, apb5 = 0.0, apb6 = 0.0;
constexpr double tw1 = 1329.31, tw2 = 0.0074615, tw3 = 0.85e5, tw4 = 40.637, tw5 = 275.0;
constexpr double sc = 0.6, vent_ice1 = 0.65, vent_ice2 = 0.44, vent_rain1 = 0.78, vent_rain2 = 0.31;

}  // namespace lfric::physics::lsp_dif_mod
