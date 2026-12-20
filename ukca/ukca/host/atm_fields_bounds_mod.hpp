// Host interface: the bounds of the host's atmosphere fields (the UM's atm_fields_bounds_mod): the array_dims type and
// tdims, which UKCA reads. The host (lfric_apps: science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp) uses
// this type for its own bounds and defines tdims.
#pragma once

namespace lfric::physics::atm_fields_bounds_mod {

struct array_dims {
  int i_start, i_end, i_len;
  int j_start, j_end, j_len;
  int k_start, k_end, k_len;
  int halo_i, halo_j;
};

extern array_dims tdims;

}  // namespace lfric::physics::atm_fields_bounds_mod
