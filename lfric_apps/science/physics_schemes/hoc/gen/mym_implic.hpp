// mym_implic (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_implic(int levels, int kst, int ken, double* aa_p, double* bb_p, double* cc_p, double* qq_p);

}  // namespace lfric::physics::hoc
