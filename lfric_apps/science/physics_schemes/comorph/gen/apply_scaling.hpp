// apply_scaling (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void apply_scaling(int n_conv_types, int n_conv_layers, int n_fields_tot, int n_points_any, int ij_first, int ij_last, float* draft_scaling_p, res_source_type* res_source_k_p);

}  // namespace lfric::physics::cm
