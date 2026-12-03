// calc_air_dens (JULES jules/science/surface/calc_air_dens_jls_mod.f90): surface air density.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void calc_air_dens(bool l_mr_physics, V2<double> qv_star, V2<double> rhostar, V2<double> rhostar_mom);

}  // namespace lfric::physics
