// leaf_lit (JULES jules/science/surface/leaf_lit_jls.f90): leaf turnover rate.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void leaf_lit(int land_pts, int veg_pts, V1<int> veg_index, int n, V1<double> fsmc, V1<double> tstar,
              V1<double> g_leaf);

}  // namespace lfric::physics
