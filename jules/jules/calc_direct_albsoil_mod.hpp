// calc_direct_albsoil_mod (JULES)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

double calc_direct_albsoil(double albdif, double cosz);

}  // namespace lfric::physics
