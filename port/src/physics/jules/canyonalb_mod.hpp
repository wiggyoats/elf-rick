// canyonalb_mod (JULES)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void canyonalb(double coszz, double hwr, double albwl, double albrd, double& albcan);

}  // namespace lfric::physics
