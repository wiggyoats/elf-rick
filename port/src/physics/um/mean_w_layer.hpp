// mean_w_layer (UM convection/mean_w_layer.f90): mass-weighted mean w over a layer.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// w is w(1:row_length, 1:rows, 1:model_levels) read through the (i,j) of each point
void mean_w_layer(int nunstable, int model_levels, V1<int> k_start, V1<int> index_i, V1<int> index_j, double depth,
                  V2<double> z_full_c, V2<double> z_half_c, V3<double> w, V2<double> dmass_theta, V1<double> w_avg);

}  // namespace lfric::physics
