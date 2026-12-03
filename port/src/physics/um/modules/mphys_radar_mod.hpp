// Mirror of mphys_radar_mod (UM): the parameters used by lspcon / lsprec_mod.
#pragma once

namespace lfric::physics::mphys_radar_mod {

constexpr double kliq = 0.93, kice = 0.174, mm6m3 = 1.0e18, ref_lim = -35.0, ref_lim_lin = 3.1623e-4;
constexpr double cf_lim = 0.01, nd_lim = 5.0e6, rho_g = 500.0, rho_i = 900.0, rho_i2 = 900.0, ref_mom = 4.0;

}  // namespace lfric::physics::mphys_radar_mod
