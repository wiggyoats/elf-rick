// relayersnow (JULES jules/science/snow/relayersnow_mod.f90): redivide the snowpack after changes in depth,
// conserving mass and energy. Fully ported (i_relayer_opt original/linear and inverse; any other value throws,
// as the Fortran ereports). Water-tracer arguments dropped (n_wtrac_jls, sice0_wtrac, sice_wtrac, sliq_wtrac).
// Dummy shapes: surft_index, nsnow = V1<int>(land_pts); rgrain0, rho0, sice0, snowfall, snowmass, tsnow0, rgrain,
// rho_snow_grnd, snowdepth = V1(land_pts); ds, rgrainl, sice, sliq, tsnow, rho_snow = V2 (land_pts, nsmax).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void relayersnow(int land_pts, int surft_pts, V1<int> surft_index, V1<double> rgrain0, V1<double> rho0,
                 V1<double> sice0, V1<double> snowfall, V1<double> snowmass, V1<double> tsnow0, V1<int> nsnow,
                 V2<double> ds, V1<double> rgrain, V2<double> rgrainl, V2<double> sice, V1<double> rho_snow_grnd,
                 V2<double> sliq, V2<double> tsnow, V2<double> rho_snow, V1<double> snowdepth);

}  // namespace lfric::physics
