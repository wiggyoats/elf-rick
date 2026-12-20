// add_conv_cloud (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void add_conv_cloud(int n_points, int n_conv_types, int n_conv_layers, int ij_first, int ij_last, int* index_ic_k_p, res_source_type* res_source_k_p, float* conv_cloud_p);

}  // namespace lfric::physics::cm
