// root_frac (JULES jules/science/surface/root_frac_jls_mod.f90): fraction of roots in each soil layer.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void root_frac(int ft, int nlayer, V1<double> dz, double rootd, V1<double> f_root);

}  // namespace lfric::physics
