// snowpack (JULES jules/science/snow/snowpack_mod.f90): snow thermodynamics and hydrology.
// Ported: the non-FLake path (zero-layer and layered snow, canopy snow tiles, i_basal_melting_opt off/instant,
// l_snow_infilt on/off, sf_diag%l_snice off). Not ported (throws): l_flake_model, l_elev_land_ice, sf_diag%l_snice.
// Dropped (water tracers, l_wtrac_jls = .false.): n_wtrac_jls, ei_surft_wtrac, infiltration_wtrac, melt_surft_wtrac,
// sice_wtrac, sliq_wtrac, snowfall_wtrac, snowmass_wtrac, sice0_wtrac.
// Dummy shapes as the Fortran: (land_pts) = V1, (land_pts,nsmax) = V2, tile_frac = V2 (land_pts, nsurft),
// l_lice_surft = V1<bool>(ntype). hcons / t_soil1_soilt are the soil (or, with FLake, lake) arrays.
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void snowpack(int surft_n, int land_pts, int surft_pts, double timestep, bool cansnowtile, V1<int> nsnow,
              V1<int> surft_index, int nsurft, V2<double> csnow, V1<double> ei_surft, V1<double> hcaps1_soilt,
              V1<double> hcons, V1<double> infiltration, V2<double> ksnow, V1<double> rho_snow_grnd,
              V1<double> smcl1_soilt, V1<double> snowfall, V1<double> sthf1_soilt, V1<double> surf_htf_surft,
              V2<double> tile_frac, V1<double> smvcst1_soilt, V2<double> ds, V1<double> melt_surft,
              V1<double> snowinc_surft, V2<double> sice, V2<double> sliq, V1<double> snomlt_sub_htf,
              V1<double> snowdepth, V1<double> snowmass, V2<double> tsnow, V1<double> t_soil1_soilt,
              V1<double> tsurf_elev_surft, V1<double> snow_soil_htf, V2<double> rho_snow, V1<double> rho0,
              V1<double> sice0, V1<double> tsnow0, strnewsfdiag& sf_diag, V1<double> non_lake_frac,
              V1<bool> l_lice_point, V1<bool> l_lice_surft, V1<double> lake_h_ice_gb, V1<double> lake_h_mxl_gb,
              V1<double> lake_depth_gb);

}  // namespace lfric::physics
