// Mirror of conversions_mod (UM): the items used so far.
#pragma once

namespace lfric::physics::conversions_mod {

constexpr double pi = 3.14159265358979323846;  // 4.0_r_def*atan(1.0_r_def)
constexpr double zerodegc = 273.15;            // zero_C_in_K

constexpr double rsec_per_hour = 3600.0;  // real(seconds_per_hour)


// (added for conv_gr)
constexpr double rsec_per_day = 86400.0;  // real(seconds_per_day) (science_conversions_mod)

constexpr double pi_bl = pi;  // real(pi, r_bl)

}  // namespace lfric::physics::conversions_mod
