// save_parcel_bl_top (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void save_parcel_bl_top(int n_fields_tot, int k, grid_type& grid, turb_type& turb, parcel_type& par_conv, parcel_type& par_bl_top);

}  // namespace lfric::physics::cm
