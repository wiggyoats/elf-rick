// phi_m_h (JULES jules/science/surface/phi_m_h.f90): stability functions for momentum and heat.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void phi_m_h(int points, int surft_pts, V1<int> surft_index, V1<int> pts_index, V1<double> recip_l_mo,
             V2<double> z_uv, V2<double> z_tq, V1<double> z0m, V1<double> z0h, V1<double> phi_m, V1<double> phi_h);

}  // namespace lfric::physics
