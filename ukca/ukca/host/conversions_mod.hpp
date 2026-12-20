// Host interface: the UM conversion UKCA reads (conversions_mod), as a copy; lfric_apps checks at compile time that it
// equals the UM's (host_module_variables.cpp).
#pragma once

namespace lfric::physics::uk::conversions_mod {
inline constexpr double pi = 3.14159265358979323846;  // 4.0_r_def*atan(1.0_r_def)
}  // namespace lfric::physics::uk::conversions_mod
