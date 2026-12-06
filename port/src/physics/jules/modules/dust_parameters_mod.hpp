// Mirror of dust_parameters_mod (UM): z0_soil (declared with no value; set by nvg_sparm; reference build
// fills uninitialised reals with a signalling NaN).
#pragma once

#include <limits>

namespace lfric::physics::dust_parameters_mod {

inline double z0_soil = std::numeric_limits<double>::signaling_NaN();

}  // namespace lfric::physics::dust_parameters_mod
