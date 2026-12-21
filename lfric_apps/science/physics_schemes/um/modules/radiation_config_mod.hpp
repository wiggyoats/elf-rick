// Mirror of radiation_config_mod (LFRic namelist module): the &radiation items used so far.
// Other kernels may add their own items (and init functions) below.
#pragma once

#include <stdexcept>
#include <string>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::radiation_config_mod {

inline int n_radstep = 0;
inline std::string topography;  // key: flat, slope, horizon
inline int n_horiz_ang = 0, n_horiz_layer = 0;

// The topography items (read by the illuminate and JULES kernels; idempotent).
inline void init_topography(const lfric::NamelistFile& nml) {
  if (nml.raw("radiation", "topography")) topography = nml.get_string("radiation", "topography");
  if (nml.raw("radiation", "n_horiz_ang")) n_horiz_ang = nml.get_int("radiation", "n_horiz_ang");
  if (nml.raw("radiation", "n_horiz_layer")) n_horiz_layer = nml.get_int("radiation", "n_horiz_layer");
}

// Items read by illuminate_kernel_mod (idempotent).
inline void init_illumination(const lfric::NamelistFile& nml) {
  n_radstep = nml.get_int("radiation", "n_radstep");
  init_topography(nml);
}


}  // namespace lfric::physics::radiation_config_mod
