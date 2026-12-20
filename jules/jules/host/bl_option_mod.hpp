// Host interface: the UM boundary-layer option JULES reads (bl_option_mod), as a copy; lfric_apps checks at compile
// time that it equals the UM's (host_module_variables.cpp).
#pragma once

namespace lfric::physics::jules_host::bl_option_mod {
inline constexpr double max_stress_grad = 0.05;
}  // namespace lfric::physics::jules_host::bl_option_mod
