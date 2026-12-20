// snowtherm (JULES jules/science/snow/snowtherm_mod.f90).
// Fortran arguments (dr_hook omitted): land_pts, surft_pts, nsnow(land_pts), surft_index(land_pts),
// ds(land_pts,nsmax), sice(land_pts,nsmax), sliq(land_pts,nsmax), csnow(land_pts,nsmax) OUT,
// ksnow(land_pts,nsmax) OUT. Both i_snow_cond_parm options are ported.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void snowtherm(int land_pts, int surft_pts, V1<int> nsnow, V1<int> surft_index, V2<double> ds, V2<double> sice,
               V2<double> sliq, V2<double> csnow, V2<double> ksnow);

}  // namespace lfric::physics
