// fcdch (JULES jules/science/surface/fcdch.f90): surface exchange coefficients, with the
// Monin-Obukhov iteration, for the sea and sea-ice points (the land-tile path with
// l_mo_buoyancy_calc, canopy drag and cor_mo_iter /= Improve_Initial_Guess throw).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// Only the arguments used on the sea/sea-ice path are passed.
void fcdch(int cor_mo_iter, int points, int surft_pts, V1<int> surft_index, V1<int> pts_index, V1<double> db,
           V2<double> vshr, V1<double> z0m, V1<double> z0h, V2<double> zh, V2<double> z1_uv, V2<double> z1_uv_top,
           V2<double> z1_tq, V2<double> z1_tq_top, V1<double> wind_profile_factor, V2<double> ddmfx, int i_surfalg,
           double charnock, V2<double> charnock_w, bool l_vegdrag, bool l_mo_buoyancy_calc, V1<double> cdv,
           V1<double> chv, V1<double> cdv_std, V1<double> v_s, V1<double> v_s_std, V1<double> recip_l_mo,
           V1<double> u_s_std);

}  // namespace lfric::physics
