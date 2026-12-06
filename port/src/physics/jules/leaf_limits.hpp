// leaf_limits (JULES jules/science/surface/leaf_limits_mod.f90): the co-limited photosynthesis rates and the
// open/closed stomata split.
//
// Not ported (throws): pft_photo_model == photo_farquhar, stomata_model /= stomata_jacobs.
// open_index / clos_index are indices into veg_index (as in the Fortran).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void leaf_limits(int ft, int land_field, int pft_photo_model, int veg_pts, V1<int> veg_index, V1<double> acr,
                 V1<double> apar, V1<double> ca, V1<double> ccp, V1<double> dq, V1<double> fsmc, V1<double> je,
                 V1<double> kc, V1<double> km, V1<double> ko, V1<double> oa, V1<double> pstar, V1<double> vcmax,
                 int& clos_pts, int& open_pts, V1<int> clos_index, V1<int> open_index, V1<double> ci,
                 V1<double> wcarb, V1<double> wexpt, V1<double> wlite);

}  // namespace lfric::physics
