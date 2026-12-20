// snow (JULES jules/science/snow/snow_mod.f90): the snow scheme, calling canopysnow, layersnow, snowtherm,
// snowpack, snowgrain, compactsnow and relayersnow (each ported in its own <name>_jls.{hpp,cpp}; snowtherm is the
// existing snowtherm_mod.{hpp,cpp}).
// Ported: layered snow (nsmax > 0, active nsmax = 3), canopy snow tiles (cansnowtile), l_snow_infilt on/off,
// graupel_options (as_snow, ignore, other = leave untouched), nsoilt = 1 (the Fortran m = 1; nsoilt is fixed at 1),
// stf_hf_snow_melt, l_snow_albedo .or. l_embedded_snow either way.
// Not ported (throws): l_flake_model (dummy and jules_surface_mod), l_elev_land_ice, sf_diag%l_snice.
// Dropped (water tracers, l_wtrac_jls = .false.): n_wtrac_jls, con_snow_wtrac, ei_surft_wtrac, con_rain_wtrac,
// ls_rain_wtrac, ls_snow_wtrac, ls_graup_wtrac, melt_surft_wtrac, snow_grnd_wtrac, snow_surft_wtrac, sice_wtrac,
// sliq_wtrac, snow_melt_wtrac, lake_snow_melt_wtrac. All other dummies keep the Fortran order and names.
// Dummy shapes as the Fortran: (land_pts) = V1; (land_pts,nsurft) / (land_pts,nsoilt) / (land_pts,npft) = V2;
// (land_pts,nsurft,nsmax) = V3; surft_pts = V1<int>(nsurft); surft_index = V2<int>(land_pts,nsurft);
// nsnow = V2<int>(land_pts,nsurft); l_lice_surft = V1<bool>(ntype). The caller passes the slices
// psparms%hcap_soilt(:,:,1), progs%smcl_soilt(:,:,1), psparms%sthf_soilt(:,:,1), progs%t_soil_soilt(:,:,1),
// psparms%smvcst_soilt(:,:,1) as V2 (land_pts, nsoilt).
#pragma once

#include "physics/jules/sf_diags_mod.hpp"
#include "physics/um/farray.hpp"

namespace lfric::physics {

void snow(int land_pts, double timestep, bool stf_hf_snow_melt, int nsurft, V1<int> surft_pts, V2<int> surft_index,
          V2<double> catch_snow, V1<double> con_snow, V1<double> con_rain, V2<double> tile_frac, V1<double> ls_snow,
          V1<double> ls_graup, V1<double> ls_rain, V2<double> ei_surft, V2<double> hcaps1_soilt, V1<double> hcons,
          V2<double> melt_surft, V2<double> snowinc_surft, V2<double> smcl1_soilt, V2<double> sthf1_soilt,
          V2<double> surf_htf_surft, V2<double> t_soil1_soilt, V2<double> tsurf_elev_surft, V2<double> tstar_surft,
          V2<double> smvcst1_soilt, V2<double> rgrain, V3<double> rgrainl, V2<double> rho_snow_grnd, V3<double> sice,
          V3<double> sliq, V2<double> snow_grnd, V2<double> snow_surft, V2<double> snowdepth, V3<double> tsnow,
          V2<int> nsnow, V3<double> ds, V1<double> hf_snow_melt, V1<double> lying_snow, V3<double> rho_snow,
          V1<double> snomlt_sub_htf, V1<double> snow_melt, V2<double> snow_soil_htf, V1<double> surf_ht_flux_ld,
          strnewsfdiag& sf_diag, V1<double> dhf_surf_minus_soil, V2<double> unload_backgrnd_pft, int npft,
          bool l_flake_model, V1<bool> l_lice_point, V1<bool> l_lice_surft, V1<double> lake_h_ice_gb,
          V1<double> hcon_lake, V1<double> ts1_lake_gb, V1<double> lake_snow_melt, V1<double> non_lake_frac,
          V1<double> lake_h_mxl_gb, V1<double> lake_depth_gb);

}  // namespace lfric::physics
