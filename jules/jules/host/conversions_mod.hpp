// Host interface: the UM conversions JULES reads (conversions_mod), as copies; lfric_apps checks at compile time that
// each equals the UM's (host_module_variables.cpp).
#pragma once

namespace lfric::physics::jules_host::conversions_mod {
inline constexpr double pi = 3.14159265358979323846;  // 4.0_r_def*atan(1.0_r_def)
inline constexpr double zerodegc = 273.15;            // zero_C_in_K
inline constexpr double rsec_per_hour = 3600.0;       // real(seconds_per_hour)
}  // namespace lfric::physics::jules_host::conversions_mod
