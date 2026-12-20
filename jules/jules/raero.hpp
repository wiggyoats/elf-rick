// raero (JULES jules/science/surface/raero_jls.f90): aerodynamic resistance of a vegetated tile.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// rib, wind and z1 are (tdims%i_start:tdims%i_end, tdims%j_start:tdims%j_end) views.
void raero(int land_pts, V1<int> land_index, int veg_pts, V1<int> veg_index, V2<double> rib, V2<double> wind,
           V1<double> z0h, V1<double> z0m, V2<double> z1, V1<double> ra);

}  // namespace lfric::physics
