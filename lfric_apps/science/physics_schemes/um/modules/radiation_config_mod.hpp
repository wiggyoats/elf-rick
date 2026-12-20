// Mirror of radiation_config_mod (LFRic namelist module): the &radiation items used so far.
// Other kernels may add their own items (and init functions) below.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::radiation_config_mod {

inline int n_radstep = 0;
inline std::string topography;  // key: flat, slope, horizon

// Items read by illuminate_kernel_mod (idempotent).
inline void init_illumination(const lfric::NamelistFile& nml) {
  n_radstep = nml.get_int("radiation", "n_radstep");
  topography = nml.get_string("radiation", "topography");
}


}  // namespace lfric::physics::radiation_config_mod
