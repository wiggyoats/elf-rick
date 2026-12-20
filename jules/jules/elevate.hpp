// elevate (JULES jules/science/surface/elevate.f90).
// Fortran arguments (dr_hook omitted): land_pts, nsurft, n_wtrac_jls [omitted], surft_pts(nsurft),
// land_index(land_pts), surft_index(land_pts,nsurft), tl_1, qw_1, pstar (tdims i,j), surf_hgt(land_pts,nsurft),
// l_elev_absolute_height(nsurft), z_land (tdims i,j), t_elev(land_pts,nsurft) OUT, q_elev(land_pts,nsurft) OUT,
// qw_1_wtrac [omitted], q_elev_wtrac [omitted]. The water-tracer block (l_wtrac_jls = .false. in LFRic) is not
// ported. The 2-D arrays must be contiguous (tdims halos 0). Uses t_i_length, t_j_length (theta_field_sizes).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void elevate(int land_pts, int nsurft, V1<int> surft_pts, V1<int> land_index, V2<int> surft_index, V2<double> tl_1,
             V2<double> qw_1, V2<double> pstar, V2<double> surf_hgt, V1<bool> l_elev_absolute_height,
             V2<double> z_land, V2<double> t_elev, V2<double> q_elev);

}  // namespace lfric::physics
