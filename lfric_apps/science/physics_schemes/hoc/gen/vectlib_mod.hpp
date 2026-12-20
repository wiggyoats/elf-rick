// vectlib_mod (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void powr_v(int& n, double* x_p, double& power, double* z_p);

}  // namespace lfric::physics::hoc
