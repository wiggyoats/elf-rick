// sf_rib (JULES jules/science/surface/sf_rib.f90): bulk Richardson number and buoyancy difference.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void sf_rib(int points, int surft_pts, V1<int> pts_index, V1<int> surft_index, V2<double> bq_1, V2<double> bt_1,
            V1<double> qstar, V1<double> q_elev, V1<double> resft, V1<double> t_elev, V1<double> tstar,
            V2<double> vshr, V1<double> z0h, V1<double> z0m, V1<double> zdt, V2<double> z1_tq, V2<double> z1_uv,
            bool l_vegdrag, V1<double> rib, V1<double> db);

}  // namespace lfric::physics
