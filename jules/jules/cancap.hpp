// cancap (JULES jules/science/surface/cancap_jls.f90): canopy heat capacity and vegetation fraction.
//
// Not passed: veg_state (only read when l_red, which throws) and dvi_cpft (crop tiles only; l_crop throws).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void cancap(int land_pts, int veg_pts, V1<int> veg_index, int can_model, int ft, V1<double> ht, V1<double> lai,
            V1<double> canhc, V1<double> vfrac);

}  // namespace lfric::physics
