// snowgrain (JULES jules/science/snow/snowgrain_mod.f90): growth of snow grains. Fully ported (both
// i_grain_growth_opt values; an unrecognised value leaves rate = snow_ggr(1), as the Fortran SELECT CASE does).
// Dummy shapes: nsnow, surft_index = V1<int>(land_pts); sice, tsnow, rgrainl = V2 (land_pts, nsmax); others V1(land_pts).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void snowgrain(int land_pts, int surft_pts, double timestep, V1<int> nsnow, V1<int> surft_index, V2<double> sice,
               V1<double> snowfall, V1<double> snowmass, V2<double> tsnow, V1<double> tstar_surft, V1<double> rgrain,
               V2<double> rgrainl, V1<double> rgrain0);

}  // namespace lfric::physics
