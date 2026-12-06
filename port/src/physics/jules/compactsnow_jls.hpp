// compactsnow (JULES jules/science/snow/compactsnow_mod.f90): mechanical compaction of snow. Fully ported.
// Dummy shapes: nsnow, surft_index = V1<int>(land_pts); sice, sliq, tsnow, rho_snow (inout), ds (out) = V2 (land_pts, nsmax).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void compactsnow(int land_pts, int surft_pts, double timestep, V1<int> nsnow, V1<int> surft_index, V2<double> sice,
                 V2<double> sliq, V2<double> tsnow, V2<double> rho_snow, V2<double> ds);

}  // namespace lfric::physics
