// fields_2d_mod (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void fields_2d_set_addresses();
void fields_2d_scaling(int ij_first, int ij_last, int n_conv_types, int n_conv_layers, float* closure_scaling_p, float* fields_2d_p);

}  // namespace lfric::physics::cm
