// hydrol (JULES jules/science/soil/hydrol_jls_mod.f90). See the header for what is ported / dropped / thrown.
#include "physics/jules/hydrol_jls.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/calc_baseflow_jules_jls.hpp"
#include "physics/jules/ice_htc_jls.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"
#include "physics/jules/modules/jules_soil_biogeochem_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/soil_htc_jls.hpp"
#include "physics/jules/soil_hyd_jls.hpp"
#include "physics/jules/soil_hyd_wt_jls.hpp"
#include "physics/jules/soilmc_jls.hpp"
#include "physics/jules/surf_hyd_jls.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
// Slices x(:,m) of a (land_pts,nsoilt) array as the (land_pts) dummy of the callee.
template <class T>
V1<T> sl2(V2<T> a, int m) {
  return {a.p + std::size_t(m - a.lo2) * a.n1, 1, a.n1};
}
// Slices x(:,m,:) of a (land_pts,nsoilt,k) array (nsoilt = 1) as the (land_pts,k) dummy of the callee, whose
// dim-2 lower bound is lo2 (0 for the 0:sm_levels arrays). Valid as a contiguous view because nsoilt = 1.
template <class T>
V2<T> sl3(V3<T> a, int m, int lo2) {
  return {a.p + std::size_t(m - a.lo2) * a.n1, 1, a.n1, lo2, a.n3};
}
// Slices x(:,m,:,:) of a (land_pts,nsoilt,k,l) array (nsoilt = 1) as the (land_pts,k,l) dummy.
template <class T>
V3<T> sl4(V4<T> a, int m) {
  return {a.p + std::size_t(m - a.lo2) * a.n1, 1, a.n1, 1, a.n3, 1, a.n4};
}
}  // namespace

void hydrol(int land_pts, int soil_pts, int lice_pts, int sm_levels, int npft, int nsurft, int dim_cs1,
            int asteps_since_triffid, double timestep, V1<bool> l_lice_surft, bool l_inland, bool l_pdm,
            bool l_soil_sat_down, bool l_top, bool stf_sub_surf_roff, V1<int> soil_index, V1<int> lice_index,
            V1<int> surft_pts, V2<int> surft_index, V2<int> nsnow_surft, V3<double> bexp_soilt,
            V3<double> hcap_soilt, V3<double> hcon_soilt, V3<double> satcon_soilt, V3<double> sathh_soilt,
            V3<double> smvcst_soilt, V3<double> smvcwt_soilt, V2<double> catch_surft, V2<double> infil_surft,
            V1<double> non_lake_frac, V1<double> slope_gb, V2<double> tile_frac, V1<double> con_rainfrac_land,
            V1<double> con_rain_land, V1<double> ls_rainfrac_land, V1<double> ls_rain_land,
            V1<double> surf_ht_flux_ld, V2<double> ecan_surft, V3<double> ext_soilt,
            V2<double> snowdepth_surft, V2<double> melt_surft, V1<double> snow_melt, V2<double> snow_soil_htf,
            V2<double> a_fsat_soilt, V2<double> c_fsat_soilt, V2<double> a_fwet_soilt, V2<double> c_fwet_soilt,
            V2<double> fexp_soilt, V2<double> ti_mean_soilt, V2<double> npp_soilt, V1<double> inlandout_atm_gb,
            V2<double> canopy_surft, V3<double> smcl_soilt, V3<double> sthf_soilt, V3<double> sthu_soilt,
            V2<double> tsoil_deep_gb, V3<double> t_soil_soilt, V3<double> t_soil_soilt_acc,
            V2<double> tsurf_elev_surft, V2<double> fsat_soilt, V2<double> fwetl_soilt, V2<double> sthzw_soilt,
            V2<double> zw_soilt, V4<double> cs_pool_soilt, V4<double> resp_s_soilt, V2<double> cs_ch4_soilt,
            V2<double> fch4_wetl_acc_soilt, V2<double> substr_ch4, V2<double> mic_ch4, V2<double> mic_act_ch4,
            V2<double> acclim_ch4, V3<double> n_inorg_avail_pft, V3<double> n_inorg_soilt_lyrs,
            V1<double> n_leach_gb_acc, V1<double> canopy_gb, V2<double> smc_soilt, V2<double> drain_soilt,
            V2<double> dun_roff_soilt, V1<double> sub_surf_roff_gb, V1<double> surf_roff_gb,
            V1<double> tot_tfall_gb, V2<double> tot_tfall_surft, V3<double> w_flux_soilt, V2<double> qbase_soilt,
            V3<double> qbase_l_soilt, V2<double> qbase_zw_soilt, V2<double> fch4_wetl_soilt,
            V2<double> fch4_wetl_cs_soilt, V2<double> fch4_wetl_npp_soilt, V2<double> fch4_wetl_resps_soilt,
            V2<double> n_leach_soilt, int soil_pts_domain) {
  const bool any_soil = (soil_pts_domain >= 0 ? soil_pts_domain : soil_pts) != 0;
  using jules_hydrology_mod::l_wetland_unfrozen;
  using jules_hydrology_mod::ti_max;
  using jules_hydrology_mod::zw_max;
  using namespace jules_soil_biogeochem_mod;
  using water_constants_mod::rho_water;
  (void)npft;
  (void)l_lice_surft;
  (void)hcon_soilt;
  (void)smvcwt_soilt;
  (void)fch4_wetl_acc_soilt;
  (void)substr_ch4;
  (void)mic_ch4;
  (void)mic_act_ch4;
  (void)acclim_ch4;
  (void)n_inorg_avail_pft;
  (void)n_inorg_soilt_lyrs;
  (void)n_leach_gb_acc;
  (void)n_leach_soilt;
  (void)npp_soilt;
  (void)snow_soil_htf;
  (void)tsurf_elev_surft;

  const int nsoilt = smcl_soilt.n2;  // ancil_info nsoilt
  if (nsoilt != 1) throw std::runtime_error("hydrol: nsoilt /= 1 not ported");
  if (sm_levels != jules_soil_mod::sm_levels) throw std::runtime_error("hydrol: sm_levels /= 4 not ported");
  const int dim_cslayer = cs_pool_soilt.n3;  // ancil_info dim_cslayer
  const V1<double> dzsoil{jules_soil_mod::dzsoil, 1, jules_soil_mod::sm_levels};

  // ---- local arrays (uninitialised ones hold the reference build's signalling NaN) ----
  A2<double> dsmc_dt_soilt(1, land_pts, 1, nsoilt);
  A3<double> ksz_soilt(1, land_pts, 1, nsoilt, 0, sm_levels);
  A2<double> top_crit_soilt(1, land_pts, 1, nsoilt), dumtop_crit_soilt(1, land_pts, 1, nsoilt);
  A1<double> zdepth(0, sm_levels);
  A2<double> surf_roff_inc_soilt(1, land_pts, 1, nsoilt), surf_roff_soilt(1, land_pts, 1, nsoilt),
      sub_surf_roff_soilt(1, land_pts, 1, nsoilt);
  A3<double> smcl_old_soilt(1, land_pts, 1, nsoilt, 1, sm_levels);
  A3<double> smclsat_soilt(1, land_pts, 1, nsoilt, 1, sm_levels);
  A2<double> smclzw_soilt(1, land_pts, 1, nsoilt), smclsatzw_soilt(1, land_pts, 1, nsoilt);
  const V2<double> dsmc_dt = dsmc_dt_soilt.view(),
                   dumtop_crit = dumtop_crit_soilt.view(), surf_roff_s = surf_roff_soilt.view(),
                   surf_roff_inc = surf_roff_inc_soilt.view(), sub_surf_roff_s = sub_surf_roff_soilt.view(),
                   smclzw = smclzw_soilt.view(), smclsatzw = smclsatzw_soilt.view();
  const V3<double> ksz3 = ksz_soilt.view(), smclsat3 = smclsat_soilt.view();
  int i, m;

  // Soil carbon for the methane wetland (1pool model): only cs_ch4_soilt is set here
  if (soil_bgc_model == soil_model_1pool) {
    for (m = 1; m <= nsoilt; ++m) {
      for (int j = 1; j <= soil_pts; ++j) {
        i = soil_index(j);
        cs_ch4_soilt(i, m) = 0.0;
        for (int n = 1; n <= dim_cslayer; ++n) {
          cs_ch4_soilt(i, m) = cs_ch4_soilt(i, m) + cs_pool_soilt(i, m, n, 1);
        }
      }
    }
  }

  // Store the soil moisture before the update (used only by n_leach)
  for (int n = 1; n <= sm_levels; ++n) {
    for (m = 1; m <= nsoilt; ++m) {
      for (i = 1; i <= land_pts; ++i) {
        smcl_old_soilt(i, m, n) = smcl_soilt(i, m, n);
      }
    }
  }

  // Initialise the water fluxes between layers
  for (int n = 0; n <= sm_levels; ++n) {
    for (m = 1; m <= nsoilt; ++m) {
      for (i = 1; i <= land_pts; ++i) {
        w_flux_soilt(i, m, n) = 0.0;
      }
    }
  }

  // Layer depths
  zdepth(0) = 0.0;
  for (int n = 1; n <= sm_levels; ++n) {
    zdepth(n) = zdepth(n - 1) + dzsoil(n);
  }

  // Canopy and surface hydrology
  surf_hyd(land_pts, nsurft, sm_levels, soil_pts, timestep, l_top, l_pdm, surft_pts, surft_index, soil_index,
           catch_surft, ecan_surft, tile_frac, non_lake_frac, infil_surft, con_rain_land, ls_rain_land,
           con_rainfrac_land, ls_rainfrac_land, melt_surft, slope_gb, snow_melt, fsat_soilt, smvcst_soilt,
           sthf_soilt, sthu_soilt, canopy_surft, canopy_gb, dsmc_dt, surf_roff_gb, tot_tfall_gb, tot_tfall_surft,
           dun_roff_soilt, surf_roff_s);

  // Saturated hydraulic conductivity of the layers
  for (int n = 0; n <= sm_levels; ++n) {
    for (m = 1; m <= nsoilt; ++m) {
      for (int j = 1; j <= soil_pts; ++j) {
        i = soil_index(j);
        ksz_soilt(i, m, n) = satcon_soilt(i, m, n);
      }
    }
  }

  for (int n = 1; n <= sm_levels; ++n) {
    for (m = 1; m <= nsoilt; ++m) {
      for (int j = 1; j <= soil_pts; ++j) {
        i = soil_index(j);
        smclsat_soilt(i, m, n) = rho_water * dzsoil(n) * smvcst_soilt(i, m, n);
        qbase_l_soilt(i, m, n) = 0.0;
        // (qbase_l_unfr_soilt, dumsthf_soilt: used only with l_wetland_unfrozen, not ported)
      }
    }
  }

  for (m = 1; m <= nsoilt; ++m) {
    for (i = 1; i <= land_pts; ++i) {
      qbase_soilt(i, m) = 0.0;
      qbase_zw_soilt(i, m) = 0.0;
      drain_soilt(i, m) = 0.0;
      surf_roff_inc_soilt(i, m) = 0.0;
      // (wutot_soilt, qbase_unfr_soilt, zw_inund_soilt: used only with l_wetland_unfrozen, not ported)
    }
  }

  // TOPMODEL base flow
  if (l_top) {
    if (any_soil) {
      for (m = 1; m <= nsoilt; ++m) {
        calc_baseflow_jules(land_pts, sm_levels, soil_pts, soil_index, sl3<double>(bexp_soilt, m, 1),
                            sl2<double>(fexp_soilt, m), sl3<double>(sthf_soilt, m, 1), sl2<double>(ti_mean_soilt, m),
                            zdepth, sl2<double>(zw_soilt, m), sl3<double>(ksz3, m, 0), sl2<double>(qbase_soilt, m),
                            sl3<double>(qbase_l_soilt, m, 1), sl2<double>(dumtop_crit, m));
      }

      if (l_wetland_unfrozen) {
        throw std::runtime_error("hydrol: l_wetland_unfrozen (calc_zw_inund) not ported");
      } else {
        for (m = 1; m <= nsoilt; ++m) {
          for (i = 1; i <= land_pts; ++i) {
            top_crit_soilt(i, m) = dumtop_crit_soilt(i, m);
          }
        }
      }
    }
  }  // l_top

  // Re-route inland basin flow
  if (l_inland) {
    for (i = 1; i <= land_pts; ++i) {
      dsmc_dt_soilt(i, 1) = dsmc_dt_soilt(i, 1) + inlandout_atm_gb(i);
    }
  }

  if (any_soil) {
    // (l_irrig_dmd = .false.: the irrigation branch with soil_hyd_update is not ported)
    for (m = 1; m <= nsoilt; ++m) {
      soil_hyd(land_pts, sm_levels, soil_pts, timestep, l_top, l_soil_sat_down, soil_index,
               sl3<double>(bexp_soilt, m, 1), dzsoil, sl3<double>(ext_soilt, m, 1), sl2<double>(dsmc_dt, m),
               sl3<double>(ksz3, m, 0), sl3<double>(sathh_soilt, m, 1), sl2<double>(sthzw_soilt, m),
               sl3<double>(smvcst_soilt, m, 1), sl3<double>(qbase_l_soilt, m, 1), zdepth,
               sl3<double>(smcl_soilt, m, 1), sl3<double>(sthu_soilt, m, 1), sl3<double>(smclsat3, m, 1),
               sl3<double>(w_flux_soilt, m, 0), sl2<double>(smclzw, m), sl2<double>(smclsatzw, m));
    }

    if (nsoilt == 1) {
      m = 1;
      soil_hyd_wt(land_pts, sm_levels, soil_pts, m, nsoilt, timestep, stf_sub_surf_roff, l_top, soil_index,
                  sl3<double>(bexp_soilt, m, 1), sl2<double>(dsmc_dt, m),
                  sl3<double>(sathh_soilt, m, 1), sl3<double>(smclsat3, m, 1), sl2<double>(smclsatzw, m),
                  sl3<double>(smvcst_soilt, m, 1), sl3<double>(w_flux_soilt, m, 0), sl3<double>(smcl_soilt, m, 1),
                  surf_roff_gb, sl3<double>(qbase_l_soilt, m, 1), sl2<double>(smclzw, m), sl2<double>(zw_soilt, m),
                  sl2<double>(sub_surf_roff_s, m), sl2<double>(drain_soilt, m), sl2<double>(qbase_soilt, m),
                  sl2<double>(sthzw_soilt, m), sl2<double>(surf_roff_inc, m));

      for (i = 1; i <= land_pts; ++i) sub_surf_roff_gb(i) = sub_surf_roff_soilt(i, m);
      for (i = 1; i <= land_pts; ++i) surf_roff_soilt(i, m) = surf_roff_soilt(i, m) + surf_roff_inc_soilt(i, m);
    }
    // (nsoilt > 1 is rejected above)

    // Saturated fraction and wetland fraction (TOPMODEL)
    if (l_top) {
      for (m = 1; m <= nsoilt; ++m) {
        for (i = 1; i <= land_pts; ++i) {
          fsat_soilt(i, m) = 0.0;
          fwetl_soilt(i, m) = 0.0;

          if (smvcst_soilt(i, m, sm_levels) <= 0.0) {
            zw_soilt(i, m) = zw_max;
          }
        }

        for (int j = 1; j <= soil_pts; ++j) {
          i = soil_index(j);
          qbase_zw_soilt(i, m) = qbase_l_soilt(i, m, sm_levels + 1);

          // (l_wetland_unfrozen = .false. here)
          fsat_soilt(i, m) = a_fsat_soilt(i, m) * std::exp(-c_fsat_soilt(i, m) * top_crit_soilt(i, m));
          fwetl_soilt(i, m) = a_fwet_soilt(i, m) * std::exp(-c_fwet_soilt(i, m) * top_crit_soilt(i, m));

          if (top_crit_soilt(i, m) >= ti_max) {
            fsat_soilt(i, m) = 0.0;
            fwetl_soilt(i, m) = 0.0;
          }
        }
      }
    }  // l_top

  } else {  // soil pts
    if (stf_sub_surf_roff) {
      for (i = 1; i <= land_pts; ++i) {
        sub_surf_roff_gb(i) = 0.0;
      }
    }
  }  // soil_pts

  // Update the soil temperatures
  if (any_soil) {
    if (nsoilt == 1) {
      m = 1;
      soil_htc(land_pts, sm_levels, nsurft, soil_pts, timestep, soil_index, surft_pts, surft_index, nsnow_surft,
               sl3<double>(bexp_soilt, m, 1), dzsoil, tile_frac, non_lake_frac, sl3<double>(hcap_soilt, m, 1),
               sl3<double>(hcon_soilt, m, 0), sl3<double>(sathh_soilt, m, 1), sl3<double>(smcl_soilt, m, 1),
               snowdepth_surft, surf_ht_flux_ld, sl3<double>(smvcst_soilt, m, 1),
               sl3<double>(w_flux_soilt, m, 0), sl3<double>(sthf_soilt, m, 1), sl3<double>(sthu_soilt, m, 1),
               sl3<double>(t_soil_soilt, m, 1), tsoil_deep_gb, dim_cs1, sl4<double>(resp_s_soilt, m));
    }
  }

  // Land ice
  if (lice_pts != 0) {
    if (!jules_surface_mod::l_elev_land_ice) {
      for (m = 1; m <= nsoilt; ++m) {
        ice_htc(lice_pts, land_pts, sm_levels, timestep, lice_index, dzsoil, surf_ht_flux_ld,
                sl3<double>(t_soil_soilt, m, 1));
      }
    } else {
      throw std::runtime_error("hydrol: l_elev_land_ice (elev_htc) not ported");
    }
  }

  // Diagnose the available soil moisture in the top zsmc metres
  for (m = 1; m <= nsoilt; ++m) {
    soilmc(land_pts, sm_levels, soil_pts, soil_index, dzsoil, sl3<double>(sthu_soilt, m, 1),
           sl3<double>(smvcst_soilt, m, 1), sl3<double>(smvcwt_soilt, m, 1), sl2<double>(smc_soilt, m));
  }

  // Wetland methane: zero fluxes (soilt and ch4_wetl, which would fill them at soil points, are not ported)
  for (m = 1; m <= nsoilt; ++m) {
    for (i = 1; i <= land_pts; ++i) {
      fch4_wetl_soilt(i, m) = 0.0;
      fch4_wetl_cs_soilt(i, m) = 0.0;
      fch4_wetl_npp_soilt(i, m) = 0.0;
      fch4_wetl_resps_soilt(i, m) = 0.0;
    }
  }

  // Accumulate the soil temperatures for the layered carbon / ecosse soil models
  if ((soil_bgc_model == soil_model_4pool && l_layeredC) || soil_bgc_model == soil_model_ecosse) {
    for (m = 1; m <= nsoilt; ++m) {
      if (asteps_since_triffid == 1) {
        for (int n = 1; n <= sm_levels; ++n)
          for (i = 1; i <= land_pts; ++i) t_soil_soilt_acc(i, m, n) = 0.0;
      }
      for (int j = 1; j <= soil_pts; ++j) {
        i = soil_index(j);
        for (int n = 1; n <= sm_levels; ++n) t_soil_soilt_acc(i, m, n) = t_soil_soilt_acc(i, m, n) + t_soil_soilt(i, m, n);
      }
    }
  }

  if (soil_bgc_model == soil_model_4pool && jules_vegetation_mod::l_nitrogen) {
    throw std::runtime_error("hydrol: l_nitrogen with 4pool (n_leach) not ported");
  }
}

}  // namespace lfric::physics
