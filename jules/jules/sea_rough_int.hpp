// sea_rough_int (JULES jules/science/surface/sea_rough_int.f90): roughness lengths over the sea
// (interactive options: coare; the surf_div_int options are not ported).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sea_rough_int(int points, int surft_pts, V1<int> surft_index, V1<int> pts_index, double charnock,
                   V2<double> charnock_w, V1<double> v_s, V1<double> recip_l_mo, V1<double> z0m, V1<double> z0h);

}  // namespace lfric::physics
