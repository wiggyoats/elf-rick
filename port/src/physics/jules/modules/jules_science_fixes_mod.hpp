// Mirror of jules_science_fixes_mod (JULES): the items used by the explicit surface scheme.
#pragma once

namespace lfric::physics::jules_science_fixes_mod {

constexpr int imdi = -2147483647;
constexpr int correct_sea_only = 2;
constexpr int ip_fix_neg_snow_none = 0, ip_fix_neg_snow_none_corr = 1;

inline int ctile_orog_fix = imdi, i_fix_neg_snow = imdi;
inline bool l_accurate_rho = false, l_fix_wind_snow = false;

// jules_physics_init_mod (idempotent): these are hard-wired there.
inline void init() {
  l_accurate_rho = true;
  ctile_orog_fix = correct_sea_only;
  l_fix_wind_snow = true;
  i_fix_neg_snow = 0;
}

}  // namespace lfric::physics::jules_science_fixes_mod
