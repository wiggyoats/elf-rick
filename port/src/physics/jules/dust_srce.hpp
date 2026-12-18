// dust_srce and dust_calc_emiss_frac (UM boundary_layer/dust_srce.F90, dust_calc_emiss_frac.F90): the CLASSIC dust
// emission fluxes, as used by jules_exp with i_dust = i_dust_flux (glomap_mode ukca or dust_and_clim).
//
// The settings um_physics_init gives in that case are taken: dust_veg_emiss = 1, l_fix_size_dist, l_twobin_dust,
// l_dust_emp_sc and l_dust_clay_as_max all .false. (a different setting throws). dust_emp_scaling and
// dust_srce_ideal are not ported (l_dust_emp_sc is false).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// dust_flux_tile(land_pts, ntiles, ndiv) out (ndiv = 6).
void dust_srce(int land_pts, int ntiles, V1<int> tile_pts, V2<int> tile_index, V1<double> fland, V2<double> tstar_tile,
               V1<double> rhostar_land, V2<double> soil_layer_moisture, V2<double> snow_tile,
               V2<double> u_s_std_tile, V2<double> mrel_land, V1<double> clay_land, V1<double> sand_land,
               V1<double> ho2r2_orog, V1<double> emsc_land, V3<double> dust_flux_tile);

// dust_emiss_frac(land_pts, ntiles) out; frac(land_pts, ntype), lai_ft(land_pts, npft).
void dust_calc_emiss_frac(int land_pts, int ntiles, V1<int> tile_pts, V2<int> tile_index, V2<double> frac,
                          V2<double> lai_ft, V2<double> dust_emiss_frac);

}  // namespace lfric::physics
