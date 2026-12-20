// calc_sum_massflux (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_sum_massflux(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, parcel_type* par_conv_p, float* sum_massflux_p);

}  // namespace lfric::physics::cm
