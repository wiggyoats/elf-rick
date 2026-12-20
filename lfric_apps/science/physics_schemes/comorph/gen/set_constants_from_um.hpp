// set_constants_from_um (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_constants_from_um(int n_conv_levels, int ntra_fld, int i_tr_vars);

}  // namespace lfric::physics::cm
