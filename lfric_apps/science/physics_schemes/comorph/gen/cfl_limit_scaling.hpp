// cfl_limit_scaling (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cfl_limit_scaling(int n_conv_types, int n_conv_layers, int n_points_any, float* cfl_scaling_k_p, res_source_type* res_source_k_p, int ij_first, int ij_last, int* index_ic_k_p, float* draft_cfl_scaling_p);

}  // namespace lfric::physics::cm
