// mym_implic (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_implic(int levels, int kst, int ken, double* aa_p, double* bb_p, double* cc_p, double* qq_p);

}  // namespace lfric::physics::hoc
