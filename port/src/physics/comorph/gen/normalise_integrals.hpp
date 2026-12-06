// normalise_integrals (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void normalise_integrals(int ij_first, int ij_last, int n_conv_types, int n_conv_layers, float* fields_2d_p);

}  // namespace lfric::physics::cm
