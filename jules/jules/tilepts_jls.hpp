// tilepts (JULES jules/control/shared/tilepts_jls.f90).
// Fortran arguments (dr_hook omitted): land_pts, frac(land_pts,ntype), surft_pts(ntype) OUT,
// surft_index(land_pts,ntype) OUT, l_lice_point(land_pts), l_lice_surft(ntype) OUT.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void tilepts(int land_pts, V2<double> frac, V1<int> surft_pts, V2<int> surft_index, V1<bool> l_lice_point,
             V1<bool> l_lice_surft);

}  // namespace lfric::physics
