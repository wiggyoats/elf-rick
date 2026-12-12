// mym_errfunc (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_errfunc(int nn, double* x_p, double* y_p);

}  // namespace lfric::physics::hoc
