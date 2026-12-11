// um_ukca_init_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void aerosol_ukca_dust_only_init(int row_length, int rows, int model_levels, int bl_levels, double timestep, lg l_param_conv);
void set_ukca_field_lists();

}  // namespace lfric::physics::uk
