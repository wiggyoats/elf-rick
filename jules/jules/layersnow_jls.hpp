// layersnow (JULES jules/science/snow/layersnow_mod.f90): divide the snow pack into layers. Fully ported
// (nsmax = 3 active; the nsmax = 0 branch is ported too).
// Dummy shapes: surft_index, snowdepth, nsnow = V1 (land_pts); ds = V2 (land_pts, nsmax).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void layersnow(int land_pts, int surft_pts, V1<int> surft_index, V1<double> snowdepth, V1<int> nsnow, V2<double> ds);

}  // namespace lfric::physics
