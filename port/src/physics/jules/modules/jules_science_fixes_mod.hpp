// Mirror of jules_science_fixes_mod (JULES): the items used by the explicit surface scheme.
#pragma once

namespace lfric::physics::jules_science_fixes_mod {

constexpr int imdi = -32768;
constexpr int correct_sea_only = 2;
constexpr int ip_fix_neg_snow_none = 0, ip_fix_neg_snow_none_corr = 1;

// Values jules_physics_init_mod sets unconditionally (module defaults: imdi / .false.); init() below repeats them.
inline int ctile_orog_fix = correct_sea_only, i_fix_neg_snow = 0;
inline bool l_accurate_rho = true, l_fix_wind_snow = true;
inline bool l_fix_osa_chloro = true;  // jules_physics_init_mod sets .true. (module default .false.)

inline bool l_dtcanfix = true, l_fix_lake_ice_temperatures = true, l_fix_snow_frac = false,
            l_fix_moruses_roof_rad_coupling = false;
constexpr int ip_fix_neg_snow_v1 = 2, ip_fix_neg_snow_v2 = 3, ip_fix_neg_snow_v3 = 4;

// jules_physics_init_mod (idempotent): these are hard-wired there.
inline void init() {
  l_accurate_rho = true;
  ctile_orog_fix = correct_sea_only;
  l_fix_wind_snow = true;
  i_fix_neg_snow = 0;
}

}  // namespace lfric::physics::jules_science_fixes_mod
