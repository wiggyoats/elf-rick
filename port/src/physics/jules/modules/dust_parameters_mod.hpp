// Mirror of dust_parameters_mod (UM): z0_soil (declared with no value; set by nvg_sparm; reference build
// fills uninitialised reals with a signalling NaN).
#pragma once

#include <limits>

namespace lfric::physics::dust_parameters_mod {

// thread_local: nvg_sparm sets it in every call, from any column chunk (it is never read)
inline thread_local double z0_soil = std::numeric_limits<double>::signaling_NaN();

}  // namespace lfric::physics::dust_parameters_mod
