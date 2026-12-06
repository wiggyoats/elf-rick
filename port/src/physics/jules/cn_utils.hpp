// The parts of CN_utils_mod (JULES jules/control/shared/CN_utils_mod.f90) used by sf_stom:
// get_can_ave_fac and nleaf_from_lai.
//
// Not ported (throws): l_leaf_n_resp_fix, l_trait_phys, crop tiles (ft > nnpft, l_crop).
// nleaf_from_lai takes the can_averaging_fac that sf_stom always passes (the OPTIONAL argument is present),
// so dvi_cpft and l are not needed.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// can_averaging_fac(:) = get_can_ave_fac(ft, land_pts, veg_pts, veg_index, lai); fills all land_pts elements.
void get_can_ave_fac(int ft, int land_pts, int veg_pts, V1<int> veg_index, V1<double> lai,
                     V1<double> can_averaging_fac);

double nleaf_from_lai(int ft, double lai, double can_averaging_fac);

}  // namespace lfric::physics
