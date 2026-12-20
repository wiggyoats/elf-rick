// par_gen_distinct_layers (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void par_gen_distinct_layers(lg l_down, lg l_tracer, int ij_first, int ij_last, int n_conv_types, int& n_conv_layers, parcel_type* par_gen_tmp_p, A3<parcel_type>& par_gen);

}  // namespace lfric::physics::cm
