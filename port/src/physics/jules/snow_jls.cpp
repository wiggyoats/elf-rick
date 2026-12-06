// snow (JULES jules/science/snow/snow_mod.f90).
#include "physics/jules/snow_jls.hpp"

#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/canopysnow_jls.hpp"
#include "physics/jules/compactsnow_jls.hpp"
#include "physics/jules/layersnow_jls.hpp"
#include "physics/jules/modules/jules_albedo_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/relayersnow_jls.hpp"
#include "physics/jules/snowgrain_jls.hpp"
#include "physics/jules/snowpack_jls.hpp"
#include "physics/jules/snowtherm_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
// a(:,j) of a (land_pts, ...) V2: a Fortran column slice passed to a (land_pts) dummy.
template <class T>
V1<T> col(V2<T> a, int j) {
  return {&a(a.lo1, j), a.lo1, a.n1};
}
}  // namespace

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
          V1<double> lake_h_mxl_gb, V1<double> lake_depth_gb) {
  (void)npft;
  (void)hcon_lake;
  (void)ts1_lake_gb;
  (void)tstar_surft;
  using jules_radiation_mod::l_embedded_snow;
  using jules_radiation_mod::l_snow_albedo;
  using jules_snow_mod::graupel_as_snow;
  using jules_snow_mod::graupel_options;
  using jules_snow_mod::ignore_graupel;
  using jules_snow_mod::l_snow_infilt;
  using jules_snow_mod::nsmax;
  using jules_snow_mod::r0;
  using water_constants_mod::lf;
  constexpr int nsoilt = 1;  // ancil_info nsoilt is fixed at 1 in this port

  if (l_flake_model) throw std::runtime_error("snow: l_flake_model not ported");
  if (sf_diag.l_snice) throw std::runtime_error("snow: sf_diag%l_snice not ported");

  A2<double> csnow(1, land_pts, 1, nsmax), ksnow(1, land_pts, 1, nsmax);
  A1<double> rho0(1, land_pts), snowfall(1, land_pts), graupfall(1, land_pts), infiltration(1, land_pts),
      infil_rate_con_gbm(1, land_pts), infil_rate_ls_gbm(1, land_pts), infil_ground_con_gbm(1, land_pts),
      infil_ground_ls_gbm(1, land_pts), snowmass(1, land_pts), rgrain0(1, land_pts), sice0(1, land_pts),
      tsnow0(1, land_pts);
  A2<double> snow_can(1, land_pts, 1, nsurft);
  A2<double> ds_sl(1, land_pts, 1, nsmax), sice_sl(1, land_pts, 1, nsmax), sliq_sl(1, land_pts, 1, nsmax),
      tsnow_sl(1, land_pts, 1, nsmax), rho_snow_sl(1, land_pts, 1, nsmax), rgrainl_sl(1, land_pts, 1, nsmax);

  // Initialise gridbox variables.
  for (int i = 1; i <= land_pts; ++i) {
    lying_snow(i) = 0.0;
    snomlt_sub_htf(i) = 0.0;
    snow_melt(i) = 0.0;
    lake_snow_melt(i) = 0.0;
    infil_rate_con_gbm(i) = 0.0;
    infil_rate_ls_gbm(i) = 0.0;
    infil_ground_con_gbm(i) = 0.0;
    infil_ground_ls_gbm(i) = 0.0;
    dhf_surf_minus_soil(i) = 0.0;
  }

  // Set required snow fall
  if (graupel_options == graupel_as_snow) {
    for (int i = 1; i <= land_pts; ++i) ls_graup(i) = 0.0;
  } else if (graupel_options == ignore_graupel) {
    for (int i = 1; i <= land_pts; ++i) {
      ls_snow(i) = fmax2(0.0, ls_snow(i) - ls_graup(i));
      ls_graup(i) = 0.0;
    }
  }

  for (int n = 1; n <= nsurft; ++n) {
    const bool cansnowtile = n <= int(jules_snow_mod::cansnowtile.size()) && jules_snow_mod::cansnowtile[n - 1];

    // Set snow mass variables
    if (cansnowtile) {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int i = surft_index(k, n);
        snow_can(i, n) = snow_surft(i, n);
        snowmass(i) = snow_grnd(i, n);
        snow_can(i, n) = snow_can(i, n) + snowinc_surft(i, n);
      }
    } else {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int i = surft_index(k, n);
        snowmass(i) = snow_surft(i, n);
      }
    }

    // Copy data for this surft to the snow layer (sl) arrays
    for (int ns = 1; ns <= nsmax; ++ns)
      for (int i = 1; i <= land_pts; ++i) {
        sice_sl(i, ns) = sice(i, n, ns);
        sliq_sl(i, ns) = sliq(i, n, ns);
        tsnow_sl(i, ns) = tsnow(i, n, ns);
      }
    if (l_snow_albedo || l_embedded_snow) {
      for (int ns = 1; ns <= nsmax; ++ns)
        for (int i = 1; i <= land_pts; ++i) rgrainl_sl(i, ns) = rgrainl(i, n, ns);
    }

    // Canopy interception, throughfall and unloading of snow
    const int n_can = cansnowtile ? n : 1;
    canopysnow(land_pts, surft_pts(n), timestep, cansnowtile, col(surft_index, n), col(catch_snow, n), con_snow,
               ls_snow, ls_graup, col(unload_backgrnd_pft, n_can), col(melt_surft, n), col(snow_can.view(), n), snowfall,
               graupfall);

    // Divide snow pack into layers
    layersnow(land_pts, surft_pts(n), col(surft_index, n), col(snowdepth, n), col(nsnow, n), ds_sl);

    // Thermal properties of snow layers
    if (nsmax > 0) {
      snowtherm(land_pts, surft_pts(n), col(nsnow, n), col(surft_index, n), ds_sl, sice_sl, sliq_sl, csnow, ksnow);
    }

    // Snow thermodynamics and hydrology
    if (l_snow_infilt) {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int i = surft_index(k, n);
        if (nsnow(i, n) > 0) {
          infiltration(i) = (ls_rain(i) + con_rain(i)) * timestep;
          infil_rate_con_gbm(i) = infil_rate_con_gbm(i) + tile_frac(i, n) * con_rain(i);
          infil_rate_ls_gbm(i) = infil_rate_ls_gbm(i) + tile_frac(i, n) * ls_rain(i);
        } else {
          infiltration(i) = 0.0;
          infil_ground_con_gbm(i) = infil_ground_con_gbm(i) + tile_frac(i, n) * con_rain(i);
          infil_ground_ls_gbm(i) = infil_ground_ls_gbm(i) + tile_frac(i, n) * ls_rain(i);
        }
      }
    } else {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int i = surft_index(k, n);
        infiltration(i) = 0.0;
      }
    }

    // Soil tile (nsoilt = 1: a single soil tile)
    const int m = (nsoilt == 1) ? 1 : n;

    snowpack(n, land_pts, surft_pts(n), timestep, cansnowtile, col(nsnow, n), col(surft_index, n), nsurft, csnow,
             col(ei_surft, n), col(hcaps1_soilt, m), hcons, infiltration, ksnow, col(rho_snow_grnd, n),
             col(smcl1_soilt, m), snowfall, col(sthf1_soilt, m), col(surf_htf_surft, n), tile_frac,
             col(smvcst1_soilt, m), ds_sl, col(melt_surft, n), col(snowinc_surft, n), sice_sl, sliq_sl,
             snomlt_sub_htf, col(snowdepth, n), snowmass, tsnow_sl, col(t_soil1_soilt, m),
             col(tsurf_elev_surft, n), col(snow_soil_htf, n), rho_snow_sl, rho0, sice0, tsnow0, sf_diag,
             non_lake_frac, l_lice_point, l_lice_surft, lake_h_ice_gb, lake_h_mxl_gb, lake_depth_gb);

    // Growth of snow grains
    if (l_snow_albedo || l_embedded_snow) {
      snowgrain(land_pts, surft_pts(n), timestep, col(nsnow, n), col(surft_index, n), sice_sl, snowfall, snowmass,
                tsnow_sl, col(tstar_surft, n), col(rgrain, n), rgrainl_sl, rgrain0);
    } else {
      for (int i = 1; i <= land_pts; ++i) rgrain0(i) = r0;
    }

    if (nsmax > 0) {
      // Mechanical compaction of snow
      compactsnow(land_pts, surft_pts(n), timestep, col(nsnow, n), col(surft_index, n), sice_sl, sliq_sl, tsnow_sl,
                  rho_snow_sl, ds_sl);

      // Redivide snowpack after changes in depth, conserving mass and energy
      relayersnow(land_pts, surft_pts(n), col(surft_index, n), rgrain0, rho0, sice0, snowfall, snowmass, tsnow0,
                  col(nsnow, n), ds_sl, col(rgrain, n), rgrainl_sl, sice_sl, col(rho_snow_grnd, n), sliq_sl,
                  tsnow_sl, rho_snow_sl, col(snowdepth, n));
    }

    // Copy into final snow mass variables
    if (cansnowtile) {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int i = surft_index(k, n);
        snow_grnd(i, n) = snowmass(i);
        snow_surft(i, n) = snow_can(i, n);
      }
    } else {
      for (int k = 1; k <= surft_pts(n); ++k) {
        const int i = surft_index(k, n);
        snow_surft(i, n) = snowmass(i);
      }
    }

    // Copy data for this surft from the snow layer (sl) arrays
    for (int ns = 1; ns <= nsmax; ++ns)
      for (int i = 1; i <= land_pts; ++i) {
        ds(i, n, ns) = ds_sl(i, ns);
        sice(i, n, ns) = sice_sl(i, ns);
        sliq(i, n, ns) = sliq_sl(i, ns);
        tsnow(i, n, ns) = tsnow_sl(i, ns);
        rho_snow(i, n, ns) = rho_snow_sl(i, ns);
      }

    if (l_snow_albedo || l_embedded_snow) {
      for (int ns = 1; ns <= nsmax; ++ns)
        for (int i = 1; i <= land_pts; ++i) rgrainl(i, n, ns) = rgrainl_sl(i, ns);
    }

    // Increment gridbox lying snow and snow melt.
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int i = surft_index(k, n);
      lying_snow(i) = lying_snow(i) + tile_frac(i, n) * snow_surft(i, n);
      if (cansnowtile) lying_snow(i) = lying_snow(i) + tile_frac(i, n) * snow_grnd(i, n);
      snow_melt(i) = snow_melt(i) + tile_frac(i, n) * melt_surft(i, n);
    }
  }  // tiles

  // Calculate the total snowmelt heat flux.
  if (stf_hf_snow_melt) {
    for (int i = 1; i <= land_pts; ++i) hf_snow_melt(i) = lf * snow_melt(i);
  }

  // Calculate gridbox surface heat flux over land.
  for (int i = 1; i <= land_pts; ++i) surf_ht_flux_ld(i) = 0.0;
  for (int n = 1; n <= nsurft; ++n) {
    for (int j = 1; j <= surft_pts(n); ++j) {
      const int i = surft_index(j, n);
      surf_ht_flux_ld(i) = surf_ht_flux_ld(i) + tile_frac(i, n) * snow_soil_htf(i, n);
    }
  }

  // Remove the rainfall redirected into precipitation.
  if (l_snow_infilt) {
    for (int i = 1; i <= land_pts; ++i) {
      con_rain(i) = infil_ground_con_gbm(i);
      ls_rain(i) = infil_ground_ls_gbm(i);
    }
  }
}

}  // namespace lfric::physics
