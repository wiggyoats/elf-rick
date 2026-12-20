// surf_hyd (JULES jules/science/soil/surf_hyd_jls_mod.f90): canopy and surface hydrology.
// Ported: l_point_data (both branches), l_flake_model, l_top, nsoilt = 1 (ancil_info nsoilt is fixed at 1 here).
// Not ported (throws): l_pdm with soil_pts > 0 (pdm), nsoilt > 1 (branch absent: nsoilt is hard-coded 1).
// Dropped (water tracers, l_wtrac_jls = .false.): n_wtrac_jls, ecan_surft_wtrac, melt_surft_wtrac, snow_melt_wtrac,
// con_rain_land_wtrac, ls_rain_land_wtrac, canopy_surft_wtrac, canopy_gb_wtrac, dsmc_dt_soilt_wtrac,
// surf_roff_gb_wtrac, surf_roff_soilt_wtrac. Calls frunoff (frunoff_jls.hpp) and sieve (sieve_jls.hpp).
// Dummy shapes: (land_pts) = V1, (land_pts,nsurft) / (land_pts,nsoilt) = V2, soilt 3-D (land_pts,nsoilt,sm_levels) = V3.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void surf_hyd(int land_pts, int nsurft, int sm_levels, int soil_pts, double timestep, bool l_top, bool l_pdm,
              V1<int> surft_pts, V2<int> surft_index, V1<int> soil_index, V2<double> catch_surft,
              V2<double> ecan_surft, V2<double> tile_frac, V1<double> non_lake_frac, V2<double> infil_surft,
              V1<double> con_rain_land, V1<double> ls_rain_land, V1<double> con_rainfrac_land,
              V1<double> ls_rainfrac_land, V2<double> melt_surft, V1<double> slope_gb, V1<double> snow_melt,
              V2<double> fsat_soilt, V3<double> smvcst_soilt, V3<double> sthf_soilt, V3<double> sthu_soilt,
              V2<double> canopy_surft, V1<double> canopy_gb, V2<double> dsmc_dt_soilt, V1<double> surf_roff_gb,
              V1<double> tot_tfall_gb, V2<double> tot_tfall_surft, V2<double> dun_roff_soilt,
              V2<double> surf_roff_soilt);

}  // namespace lfric::physics
