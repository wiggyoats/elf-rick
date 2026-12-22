// jules_extra_kernel_mod (lfric_atm): the JULES "extra" scheme (soil hydrology, snow, runoff, vegetation
// parameters), ported for a domain with no land points (the BOMEX case: sea fraction 1). The Fortran sums the
// land tile fractions, and when there is no land point it returns before touching anything; any land point
// throws (the land code is not ported).
#include "interfaces/jules_interface/kernel/jules_extra.hpp"

#include <algorithm>
#include <stdexcept>

#include "support/column_chunks.hpp"
#include "support/fortran.hpp"
#include "jules/hydrol_jls.hpp"
#include "jules/infiltration_rate_jls.hpp"
#include "jules/land_state.hpp"
#include "jules/modules/jules_albedo_mod.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_hydrology_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_soil_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_urban_mod.hpp"
#include "jules/modules/nvegparm_mod.hpp"
#include "jules/modules/pftparm_mod.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/modules/jules_science_fixes_mod.hpp"
#include "jules/physiol_jls.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "jules/sf_diags_mod.hpp"
#include "jules/snow_jls.hpp"
#include "jules/sparm_jls.hpp"
#include "jules/tilepts_jls.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

#ifdef KOKKOS_ENABLE_CUDA
#include "support/device_run.hpp"
#include "interfaces/jules_interface/kernel/jules_extra_device_gen.hpp"
#endif

// Every argument except the tile fractions and their dofmap is untouched when there is no land.
#pragma GCC diagnostic ignored "-Wunused-parameter"

namespace lfric::physics {

void jules_extra_code(
    int32_t nlayers,
    int32_t seg_len,
    const double* ls_rain,
    const double* conv_rain,
    const double* ls_snow,
    const double* conv_snow,
    const double* ls_graup,
    const double* lsca_2d,
    const double* cca_2d,
    const double* tile_fraction,
    const double* leaf_area_index,
    const double* canopy_height,
    const double* snow_unload_rate,
    const double* soil_moist_wilt,
    const double* soil_moist_crit,
    const double* soil_moist_sat,
    const double* soil_cond_sat,
    const double* soil_thermal_cap,
    const double* soil_thermal_cond,
    const double* soil_suction_sat,
    const double* clapp_horn_b,
    const double* soil_roughness,
    const double* mean_topog_index,
    const double* a_sat_frac,
    const double* c_sat_frac,
    const double* a_wet_frac,
    const double* c_wet_frac,
    const double* tile_temperature,
    const double* net_prim_prod,
    const double* snowice_sublimation,
    const double* surf_heat_flux,
    const double* inland_basin_flow,
    const double* canopy_evap,
    const double* water_extraction,
    const double* thermal_cond_wet_soil,
    const double* urbztm,
    double* soil_temperature,
    double* soil_moisture,
    double* unfrozen_soil_moisture,
    double* frozen_soil_moisture,
    double* canopy_water,
    double* tile_snow_mass,
    double* tile_snow_rgrain,
    int32_t* n_snow_layers,
    double* snow_depth,
    double* snow_under_canopy,
    double* snowpack_density,
    double* snow_layer_thickness,
    double* snow_layer_ice_mass,
    double* snow_layer_liq_mass,
    double* snow_layer_temp,
    double* snow_layer_rgrain,
    double* snowice_melt,
    double* soil_sat_frac,
    double* water_table,
    double* wetness_under_soil,
    double* surface_runoff,
    double* sub_surface_runoff,
    double* soil_moisture_content,
    double* grid_snow_mass,
    double* throughfall,
    int32_t ndf_2d,
    int32_t undf_2d,
    const int32_t* map_2d,
    int32_t ndf_tile,
    int32_t undf_tile,
    const int32_t* map_tile,
    int32_t ndf_pft,
    int32_t undf_pft,
    const int32_t* map_pft,
    int32_t ndf_soil,
    int32_t undf_soil,
    const int32_t* map_soil,
    int32_t ndf_snow,
    int32_t undf_snow,
    const int32_t* map_snow) {
  using jules_control_init_mod::n_land_tile;  // nsurft
  const int nsurft = n_land_tile;
  // Whole-domain land and soil point counts: the chunks below must behave as the whole-domain call does.
  int land_pts_domain = 0;
  bool any_soil_domain = false;
  for (int i = 1; i <= seg_len; ++i) {
    // flandg(i,1) = min(sum of the tile fractions of the nsurft tiles, 1)
    double flandg = 0.0;
    for (int n = 1; n <= nsurft; ++n) flandg = flandg + tile_fraction[map_tile[(i - 1) * ndf_tile] + n - 1 - 1];
    flandg = std::min(flandg, 1.0);
    if (flandg > 0.0) {
      land_pts_domain = land_pts_domain + 1;
      // soil point: smvcst(l,1,1) > 0
      if (soil_moist_sat[map_2d[(i - 1) * ndf_2d] - 1] > 0.0) any_soil_domain = true;
    }
  }
  if (land_pts_domain == 0) return;
  const int soil_pts_domain = any_soil_domain ? 1 : 0;  // only whether it is zero matters

  // The columns are independent: they are processed in fixed chunks, in parallel; inside a chunk the column index i
  // runs 1..seg_len and the dof maps are read at column c0 + i.
  for_column_chunks("jules_extra", seg_len, [&](const int c0, const int seg_len) {
  int land_pts = 0;
  for (int i = 1; i <= seg_len; ++i) {
    double flandg = 0.0;
    for (int n = 1; n <= nsurft; ++n) flandg = flandg + tile_fraction[map_tile[(c0 + i - 1) * ndf_tile] + n - 1 - 1];
    flandg = std::min(flandg, 1.0);
    if (flandg > 0.0) land_pts = land_pts + 1;
  }
  if (land_pts == 0) {
    // the whole-domain call writes zero snow mass for the columns without land
    if (jules_hydrology_mod::l_hydrology && grid_snow_mass)
      for (int i = 1; i <= seg_len; ++i) grid_snow_mass[map_2d[(c0 + i - 1) * ndf_2d] - 1] = 0.0;
    return;
  }

  const int ntype = jules_surface_types_mod::ntype, npft = jules_surface_types_mod::npft;
  const int sm_levels = jules_soil_mod::sm_levels, nsmax = jules_snow_mod::nsmax;
  const int lf = land_pts;
  const int dim_cslayer = 1, dim_cs1 = 1;
  const double timestep = timestep_mod::timestep;
  theta_field_sizes::t_i_length = seg_len;
  theta_field_sizes::t_j_length = 1;
  auto at = [](auto* a, int idx) -> decltype(a[0])& { return a[idx - 1]; };
  auto mtile = [&](int d, int i) { return map_tile[(d - 1) + (c0 + i - 1) * ndf_tile]; };
  auto m2d = [&](int d, int i) { return map_2d[(d - 1) + (c0 + i - 1) * ndf_2d]; };
  auto mpft = [&](int d, int i) { return map_pft[(d - 1) + (c0 + i - 1) * ndf_pft]; };
  auto msoil = [&](int d, int i) { return map_soil[(d - 1) + (c0 + i - 1) * ndf_soil]; };
  auto msnow = [&](int d, int i) { return map_snow[(d - 1) + (c0 + i - 1) * ndf_snow]; };
  auto Z1 = [&](int a) { return A1<double>(1, a, 0.0); };
  auto Z2 = [&](int a, int b) { return A2<double>(1, a, 1, b, 0.0); };
  auto Z3 = [&](int a, int b, int c) { return A3<double>(1, a, 1, b, 1, c, 0.0); };
  auto U1 = [&](int a) { return A1<double>(1, a); };
  auto U2 = [&](int a, int b) { return A2<double>(1, a, 1, b); };
  // plane k of a (land,1,k) array as a (land,1) view
  auto plane = [&](A3<double>& a, int k) { return V2<double>{&a(1, 1, k), 1, lf, 1, 1}; };

  // flandg
  A1<double> flandg(1, seg_len, 0.0);
  for (int i = 1; i <= seg_len; ++i) {
    for (int n = 1; n <= nsurft; ++n) flandg(i) = flandg(i) + at(tile_fraction, mtile(1, i) + n - 1);
    flandg(i) = std::min(flandg(i), 1.0);
  }
  A1<int> land_index(1, lf, 0), surft_pts(1, ntype, 0), soil_index(1, lf, 0), lice_index(1, lf, 0);
  A2<int> surft_index(1, lf, 1, ntype, 0);
  A2<double> frac_surft = Z2(lf, ntype);
  B1 l_lice_point(lf, false), l_lice_surft(ntype, false), l_soil_point(lf, false);
  {
    int l = 0;
    for (int i = 1; i <= seg_len; ++i)
      if (flandg(i) > 0.0) land_index(++l) = i;
  }
  A2<double> ls_rain_ij(1, seg_len, 1, 1, 0.0), con_rain_ij(1, seg_len, 1, 1, 0.0), ls_snow_ij(1, seg_len, 1, 1, 0.0),
      con_snow_ij(1, seg_len, 1, 1, 0.0), cca_2d_ij(1, seg_len, 1, 1, 0.0), ls_graup_ij(1, seg_len, 1, 1, 0.0);
  for (int i = 1; i <= seg_len; ++i) {
    ls_rain_ij(i, 1) = at(ls_rain, m2d(1, i));
    con_rain_ij(i, 1) = at(conv_rain, m2d(1, i));
    ls_snow_ij(i, 1) = at(ls_snow, m2d(1, i));
    con_snow_ij(i, 1) = at(conv_snow, m2d(1, i));
    cca_2d_ij(i, 1) = at(cca_2d, m2d(1, i));
    ls_graup_ij(i, 1) = at(ls_graup, m2d(1, i));
  }
  A1<double> ls_rainfrac_gb(1, lf);
  for (int l = 1; l <= lf; ++l) ls_rainfrac_gb(l) = at(lsca_2d, m2d(1, land_index(l)));

  A2<double> ei_surft = Z2(lf, nsurft), surf_htf_surft = Z2(lf, nsurft), ecan_surft = Z2(lf, nsurft),
             melt_surft = Z2(lf, nsurft);
  for (int l = 1; l <= lf; ++l)
    for (int n = 1; n <= nsurft; ++n) {
      const int i = land_index(l);
      frac_surft(l, n) = at(tile_fraction, mtile(1, i) + n - 1) / flandg(i);
      ei_surft(l, n) = at(snowice_sublimation, mtile(1, i) + n - 1);
      surf_htf_surft(l, n) = at(surf_heat_flux, mtile(1, i) + n - 1);
      ecan_surft(l, n) = at(canopy_evap, mtile(1, i) + n - 1);
    }
  const bool smlt = false, stf_sub_surf_roff = true;
  tilepts(lf, frac_surft, surft_pts, surft_index, l_lice_point.view(), l_lice_surft.view());

  A2<double> lai_pft = Z2(lf, npft), canht_pft = Z2(lf, npft), unload_backgrnd_pft = Z2(lf, npft);
  for (int l = 1; l <= lf; ++l)
    for (int n = 1; n <= npft; ++n) {
      const int i = land_index(l);
      lai_pft(l, n) = at(leaf_area_index, mpft(1, i) + n - 1);
      canht_pft(l, n) = at(canopy_height, mpft(1, i) + n - 1);
      unload_backgrnd_pft(l, n) = at(snow_unload_rate, mpft(1, i) + n - 1);
    }
  A1<double> z0m_soil_gb = Z1(lf), ztm_gb = Z1(lf);
  for (int l = 1; l <= lf; ++l) z0m_soil_gb(l) = at(soil_roughness, m2d(1, land_index(l)));
  if (jules_urban_mod::l_urban2t)
    for (int l = 1; l <= lf; ++l) ztm_gb(l) = at(urbztm, m2d(1, land_index(l)));
  A2<double> catch_snow_surft = U2(lf, nsurft), catch_surft = U2(lf, nsurft), z0_surft = U2(lf, nsurft),
             z0h_bare_surft = U2(lf, nsurft);
  sparm(lf, nsurft, surft_pts, surft_index, frac_surft, canht_pft, lai_pft, z0m_soil_gb, catch_snow_surft, catch_surft,
        z0_surft, z0h_bare_surft, ztm_gb);

  const int nsoilt = 1;
  A2<double> fexp_soilt(1, lf, 1, nsoilt), ti_mean_soilt(1, lf, 1, nsoilt), a_fsat_soilt(1, lf, 1, nsoilt),
      c_fsat_soilt(1, lf, 1, nsoilt), a_fwet_soilt(1, lf, 1, nsoilt), c_fwet_soilt(1, lf, 1, nsoilt);
  A1<double> npp_gb(1, lf);
  for (int l = 1; l <= lf; ++l) fexp_soilt(l, 1) = 1.0;  // decrease_sath_cond
  for (int l = 1; l <= lf; ++l) {
    const int i = land_index(l);
    ti_mean_soilt(l, 1) = at(mean_topog_index, m2d(1, i));
    a_fsat_soilt(l, 1) = at(a_sat_frac, m2d(1, i));
    c_fsat_soilt(l, 1) = at(c_sat_frac, m2d(1, i));
    a_fwet_soilt(l, 1) = at(a_wet_frac, m2d(1, i));
    c_fwet_soilt(l, 1) = at(c_wet_frac, m2d(1, i));
    npp_gb(l) = at(net_prim_prod, m2d(1, i));
  }
  A2<double> tstar_surft = Z2(lf, nsurft);
  for (int l = 1; l <= lf; ++l)
    for (int n = 1; n <= nsurft; ++n) tstar_surft(l, n) = at(tile_temperature, mtile(1, land_index(l)) + n - 1);

  A3<double> satcon_soilt(1, lf, 1, 1, 0, sm_levels, 0.0), smvcwt = Z3(lf, 1, sm_levels), smvccl = Z3(lf, 1, sm_levels),
             smvcst = Z3(lf, 1, sm_levels), hcap = Z3(lf, 1, sm_levels), sathh = Z3(lf, 1, sm_levels),
             bexp = Z3(lf, 1, sm_levels), hcon = Z3(lf, 1, sm_levels), sthu = Z3(lf, 1, sm_levels),
             sthf = Z3(lf, 1, sm_levels), t_soil = Z3(lf, 1, sm_levels), smcl = Z3(lf, 1, sm_levels),
             ext_soilt = Z3(lf, 1, sm_levels);
  for (int l = 1; l <= lf; ++l) {
    const int i = land_index(l);
    satcon_soilt(l, 1, 0) = at(soil_cond_sat, m2d(1, i));
    for (int m = 1; m <= sm_levels; ++m) {
      smvcwt(l, 1, m) = at(soil_moist_wilt, m2d(1, i));
      smvccl(l, 1, m) = at(soil_moist_crit, m2d(1, i));
      smvcst(l, 1, m) = at(soil_moist_sat, m2d(1, i));
      satcon_soilt(l, 1, m) = at(soil_cond_sat, m2d(1, i));
      hcap(l, 1, m) = at(soil_thermal_cap, m2d(1, i));
      sathh(l, 1, m) = at(soil_suction_sat, m2d(1, i));
      bexp(l, 1, m) = at(clapp_horn_b, m2d(1, i));
      t_soil(l, 1, m) = at(soil_temperature, msoil(1, i) + m - 1);
      smcl(l, 1, m) = at(soil_moisture, msoil(1, i) + m - 1);
      sthu(l, 1, m) = at(unfrozen_soil_moisture, msoil(1, i) + m - 1);
      sthf(l, 1, m) = at(frozen_soil_moisture, msoil(1, i) + m - 1);
      ext_soilt(l, 1, m) = at(water_extraction, msoil(1, i) + m - 1);
    }
  }
  A2<double> hcons_soilt(1, lf, 1, nsoilt);
  for (int l = 1; l <= lf; ++l) {
    const int i = land_index(l);
    for (int m = 1; m <= sm_levels; ++m) hcon(l, 1, m) = at(soil_thermal_cond, m2d(1, i));
    hcons_soilt(l, 1) = at(thermal_cond_wet_soil, m2d(1, i));
  }
  int soil_pts = 0, lice_pts = 0;
  for (int l = 1; l <= lf; ++l) {
    if (smvcst(l, 1, 1) > 0.0) {
      soil_pts = soil_pts + 1;
      soil_index(soil_pts) = l;
      l_soil_point(l) = true;
    } else {
      lice_pts = lice_pts + 1;
      lice_index(lice_pts) = l;
      l_lice_point(l) = true;
    }
  }
  A2<double> infil_surft = Z2(lf, nsurft);
  infiltration_rate(lf, nsurft, surft_pts, surft_index, plane(satcon_soilt, 0), frac_surft, infil_surft);

  A2<double> canopy_surft = Z2(lf, nsurft), snow_surft = Z2(lf, nsurft), rgrain_surft = Z2(lf, nsurft),
             snowdepth_surft = Z2(lf, nsurft), snow_grnd_surft = Z2(lf, nsurft),
             rho_snow_grnd_surft = Z2(lf, nsurft);
  A2<int> nsnow_surft(1, lf, 1, nsurft, 0);
  A3<double> ds_surft = Z3(lf, nsurft, nsmax), sice_surft = Z3(lf, nsurft, nsmax), sliq_surft = Z3(lf, nsurft, nsmax),
             tsnow_surft = Z3(lf, nsurft, nsmax), rgrainl_surft = Z3(lf, nsurft, nsmax),
             rho_snow_surft = Z3(lf, nsurft, nsmax);
  for (int l = 1; l <= lf; ++l)
    for (int n = 1; n <= nsurft; ++n) {
      const int i = land_index(l);
      canopy_surft(l, n) = at(canopy_water, mtile(1, i) + n - 1);
      snow_surft(l, n) = at(tile_snow_mass, mtile(1, i) + n - 1);
      rgrain_surft(l, n) = at(tile_snow_rgrain, mtile(1, i) + n - 1);
      nsnow_surft(l, n) = at(n_snow_layers, mtile(1, i) + n - 1);
      snowdepth_surft(l, n) = at(snow_depth, mtile(1, i) + n - 1);
      snow_grnd_surft(l, n) = at(snow_under_canopy, mtile(1, i) + n - 1);
      rho_snow_grnd_surft(l, n) = at(snowpack_density, mtile(1, i) + n - 1);
      for (int j = 1; j <= nsmax; ++j) {
        const int i_snow = nsmax * (n - 1) + j - 1;
        ds_surft(l, n, j) = at(snow_layer_thickness, msnow(1, i) + i_snow);
        sice_surft(l, n, j) = at(snow_layer_ice_mass, msnow(1, i) + i_snow);
        sliq_surft(l, n, j) = at(snow_layer_liq_mass, msnow(1, i) + i_snow);
        tsnow_surft(l, n, j) = at(snow_layer_temp, msnow(1, i) + i_snow);
        rgrainl_surft(l, n, j) = at(snow_layer_rgrain, msnow(1, i) + i_snow);
      }
      melt_surft(l, n) = at(snowice_melt, mtile(1, i) + n - 1);
    }

  A2<double> fsat_soilt(1, lf, 1, nsoilt), zw_soilt(1, lf, 1, nsoilt), sthzw_soilt(1, lf, 1, nsoilt);
  A1<double> inlandout_atm_gb(1, lf);
  for (int l = 1; l <= lf; ++l) {
    const int i = land_index(l);
    fsat_soilt(l, 1) = at(soil_sat_frac, m2d(1, i));
    zw_soilt(l, 1) = at(water_table, m2d(1, i));
    sthzw_soilt(l, 1) = at(wetness_under_soil, m2d(1, i));
    inlandout_atm_gb(l) = at(inland_basin_flow, m2d(1, i));
  }
  A2<double> fwetl_soilt(1, lf, 1, nsoilt);

  // surf_couple_extra (lsm_id = jules)
  A1<double> ls_rain_gb = U1(lf), con_rain_gb = U1(lf), con_snow_gb = U1(lf), ls_snow_gb = U1(lf), ls_graup_gb = U1(lf),
             con_rainfrac_gb = U1(lf);
  const double confrac = jules_soil_mod::confrac;
  A2<double> sf_slope_dummy;
  if (jules_hydrology_mod::l_hydrology) {
    for (int l = 1; l <= lf; ++l) {
      const int j = (land_index(l) - 1) / seg_len + 1;
      const int i = land_index(l) - (j - 1) * seg_len;
      ls_rain_gb(l) = ls_rain_ij(i, j);
      con_rain_gb(l) = con_rain_ij(i, j);
      con_snow_gb(l) = con_snow_ij(i, j);
      ls_snow_gb(l) = ls_snow_ij(i, j);
      ls_graup_gb(l) = ls_graup_ij(i, j);
    }
    if (jules_hydrology_mod::l_var_rainfrac) {
      for (int l = 1; l <= lf; ++l) {
        const int j = (land_index(l) - 1) / seg_len + 1;
        const int i = land_index(l) - (j - 1) * seg_len;
        con_rainfrac_gb(l) = std::min(cca_2d_ij(i, j), 0.5);
        if (con_rain_gb(l) > 0.0) {
          if (con_rainfrac_gb(l) == 0.0) con_rainfrac_gb(l) = confrac;
          else if (con_rainfrac_gb(l) < 0.01) con_rainfrac_gb(l) = 0.01;
        }
        if (ls_rain_gb(l) > 0.0) {
          if (ls_rainfrac_gb(l) == 0.0) ls_rainfrac_gb(l) = 0.5;
          else if (ls_rainfrac_gb(l) < 0.01) ls_rainfrac_gb(l) = 0.01;
        }
      }
    } else {
      for (int l = 1; l <= lf; ++l) {
        con_rainfrac_gb(l) = confrac;
        ls_rainfrac_gb(l) = 1.0;
      }
    }
  }
  if (jules_hydrology_mod::l_hydrology) {
    A2<double> hf_dummy;
    A1<double> hf_snow_melt_gb(1, lf, 0.0), snow_melt_gb(1, lf, 0.0), snomlt_sub_htf_gb(1, lf, 0.0),
        sub_surf_roff_gb(1, lf, 0.0), surf_roff_gb(1, lf, 0.0), tot_tfall_gb(1, lf, 0.0);
    A2<double> snow_soil_htf = Z2(lf, nsurft), snowinc_surft = Z2(lf, nsurft), tsurf_elev_surft = Z2(lf, nsurft),
               tot_tfall_surft = Z2(lf, nsurft);
    A1<double> snow_mass_gb = U1(lf), surf_ht_flux_ld = U1(lf), dhf_surf_minus_soil = U1(lf);
    A3<double> unused_rho = Z3(lf, nsurft, nsmax);
    A1<double> lake_h_ice_gb = Z1(lf), hcon_lake = Z1(lf), ts1_lake_gb = Z1(lf), lake_snow_melt = Z1(lf),
               non_lake_frac = Z1(lf), lake_h_mxl_gb = Z1(lf), lake_depth_gb = Z1(lf);
    strnewsfdiag sf_diag;
    snow(lf, timestep, smlt, nsurft, surft_pts, surft_index, catch_snow_surft, con_snow_gb, con_rain_gb, frac_surft,
         ls_snow_gb, ls_graup_gb, ls_rain_gb, ei_surft, plane(hcap, 1), V1<double>{&hcons_soilt(1, 1), 1, lf}, melt_surft,
         snowinc_surft, plane(smcl, 1), plane(sthf, 1), surf_htf_surft, plane(t_soil, 1), tsurf_elev_surft,
         tstar_surft, plane(smvcst, 1), rgrain_surft, rgrainl_surft, rho_snow_grnd_surft, sice_surft, sliq_surft,
         snow_grnd_surft, snow_surft, snowdepth_surft, tsnow_surft, nsnow_surft, ds_surft, hf_snow_melt_gb,
         snow_mass_gb, rho_snow_surft, snomlt_sub_htf_gb, snow_melt_gb, snow_soil_htf, surf_ht_flux_ld, sf_diag,
         dhf_surf_minus_soil, unload_backgrnd_pft, npft, jules_surface_mod::l_flake_model, l_lice_point.view(),
         l_lice_surft.view(), lake_h_ice_gb, hcon_lake, ts1_lake_gb, lake_snow_melt, non_lake_frac, lake_h_mxl_gb,
         lake_depth_gb);

    A2<double> slope_gb_dummy;
    A1<double> slope_gb = Z1(lf);
    A3<double> t_soil_acc = Z3(lf, 1, sm_levels);
    A2<double> tsoil_deep_gb = Z2(lf, 1);
    A4<double> cs_pool_soilt(1, lf, 1, 1, 1, dim_cslayer, 1, dim_cs1, 0.0),
        resp_s_soilt(1, lf, 1, 1, 1, dim_cslayer, 1, dim_cs1, 0.0);
    A2<double> cs_ch4 = Z2(lf, 1), fch4_acc = Z2(lf, 1), substr_ch4 = Z2(lf, 1), mic_ch4 = Z2(lf, 1),
               mic_act_ch4 = Z2(lf, 1), acclim_ch4 = Z2(lf, 1);
    A3<double> n_inorg_avail_pft = Z3(lf, npft, dim_cslayer), n_inorg_soilt_lyrs = Z3(lf, 1, dim_cslayer);
    A1<double> n_leach_gb_acc = Z1(lf), canopy_gb = Z1(lf);
    A2<double> smc_soilt = Z2(lf, 1), drain_soilt = Z2(lf, 1), dun_roff_soilt = Z2(lf, 1), qbase_soilt = Z2(lf, 1),
               qbase_zw_soilt = Z2(lf, 1), fch4_wetl_soilt = Z2(lf, 1), fch4_wetl_cs_soilt = Z2(lf, 1),
               fch4_wetl_npp_soilt = Z2(lf, 1), fch4_wetl_resps_soilt = Z2(lf, 1), n_leach_soilt = Z2(lf, 1);
    A3<double> w_flux_soilt(1, lf, 1, 1, 0, sm_levels), qbase_l_soilt(1, lf, 1, 1, 1, sm_levels + 1);
    const int asteps_since_triffid = 31173;
    hydrol(lf, soil_pts, lice_pts, sm_levels, npft, nsurft, dim_cs1, asteps_since_triffid, timestep,
           l_lice_surft.view(), jules_hydrology_mod::l_inland, jules_hydrology_mod::l_pdm,
           jules_soil_mod::l_soil_sat_down, jules_hydrology_mod::l_top, stf_sub_surf_roff, soil_index, lice_index,
           surft_pts, surft_index, nsnow_surft, bexp, hcap, hcon, satcon_soilt, sathh, smvcst, smvcwt, catch_surft,
           infil_surft, non_lake_frac, slope_gb, frac_surft, con_rainfrac_gb, con_rain_gb, ls_rainfrac_gb, ls_rain_gb,
           surf_ht_flux_ld, ecan_surft, ext_soilt, snowdepth_surft, melt_surft, snow_melt_gb, snow_soil_htf,
           a_fsat_soilt, c_fsat_soilt, a_fwet_soilt, c_fwet_soilt, fexp_soilt, ti_mean_soilt,
           V2<double>{&npp_gb(1), 1, lf, 1, 1}, inlandout_atm_gb, canopy_surft, smcl, sthf, sthu, tsoil_deep_gb,
           t_soil, t_soil_acc, tsurf_elev_surft, fsat_soilt, fwetl_soilt, sthzw_soilt, zw_soilt, cs_pool_soilt,
           resp_s_soilt, cs_ch4, fch4_acc, substr_ch4, mic_ch4, mic_act_ch4, acclim_ch4, n_inorg_avail_pft,
           n_inorg_soilt_lyrs, n_leach_gb_acc, canopy_gb, smc_soilt, drain_soilt, dun_roff_soilt, sub_surf_roff_gb,
           surf_roff_gb, tot_tfall_gb, tot_tfall_surft, w_flux_soilt, qbase_soilt, qbase_l_soilt, qbase_zw_soilt,
           fch4_wetl_soilt, fch4_wetl_cs_soilt, fch4_wetl_npp_soilt, fch4_wetl_resps_soilt, n_leach_soilt, soil_pts_domain);

    A2<double> snow_mass_ij(1, seg_len, 1, 1, 0.0);
    for (int l = 1; l <= lf; ++l) {
      const int j = (land_index(l) - 1) / seg_len + 1;
      const int i = land_index(l) - (j - 1) * seg_len;
      snow_mass_ij(i, j) = snow_mass_gb(l);
    }

    // outputs
    for (int n = 1; n <= nsurft; ++n)
      for (int l = 1; l <= lf; ++l) {
        const int i = land_index(l);
        at(canopy_water, mtile(1, i) + n - 1) = canopy_surft(l, n);
        at(tile_snow_mass, mtile(1, i) + n - 1) = snow_surft(l, n);
        at(n_snow_layers, mtile(1, i) + n - 1) = nsnow_surft(l, n);
        at(snow_depth, mtile(1, i) + n - 1) = snowdepth_surft(l, n);
        at(tile_snow_rgrain, mtile(1, i) + n - 1) = rgrain_surft(l, n);
        at(snow_under_canopy, mtile(1, i) + n - 1) = snow_grnd_surft(l, n);
        at(snowpack_density, mtile(1, i) + n - 1) = rho_snow_grnd_surft(l, n);
        at(snowice_melt, mtile(1, i) + n - 1) = melt_surft(l, n);
      }
    for (int n = 1; n <= nsurft; ++n)
      for (int j = 1; j <= nsmax; ++j)
        for (int l = 1; l <= lf; ++l) {
          const int i = land_index(l);
          const int i_snow = nsmax * (n - 1) + j - 1;
          at(snow_layer_thickness, msnow(1, i) + i_snow) = ds_surft(l, n, j);
          at(snow_layer_ice_mass, msnow(1, i) + i_snow) = sice_surft(l, n, j);
          at(snow_layer_liq_mass, msnow(1, i) + i_snow) = sliq_surft(l, n, j);
          at(snow_layer_temp, msnow(1, i) + i_snow) = tsnow_surft(l, n, j);
          at(snow_layer_rgrain, msnow(1, i) + i_snow) = rgrainl_surft(l, n, j);
        }
    for (int m = 1; m <= sm_levels; ++m)
      for (int l = 1; l <= lf; ++l) {
        const int i = land_index(l);
        at(soil_temperature, msoil(1, i) + m - 1) = t_soil(l, 1, m);
        at(soil_moisture, msoil(1, i) + m - 1) = smcl(l, 1, m);
        at(unfrozen_soil_moisture, msoil(1, i) + m - 1) = sthu(l, 1, m);
        at(frozen_soil_moisture, msoil(1, i) + m - 1) = sthf(l, 1, m);
      }
    for (int l = 1; l <= lf; ++l) {
      const int i = land_index(l);
      at(soil_sat_frac, m2d(1, i)) = fsat_soilt(l, 1);
      at(water_table, m2d(1, i)) = zw_soilt(l, 1);
      at(wetness_under_soil, m2d(1, i)) = sthzw_soilt(l, 1);
      at(surface_runoff, m2d(1, i)) = surf_roff_gb(l) * flandg(i);
      at(sub_surface_runoff, m2d(1, i)) = sub_surf_roff_gb(l) * flandg(i);
    }
    if (soil_moisture_content)
      for (int l = 1; l <= lf; ++l) at(soil_moisture_content, m2d(1, land_index(l))) = smc_soilt(l, 1);
    if (grid_snow_mass)
      for (int i = 1; i <= seg_len; ++i) at(grid_snow_mass, m2d(1, i)) = snow_mass_ij(i, 1);
    if (throughfall)
      for (int n = 1; n <= nsurft; ++n)
        for (int l = 1; l <= lf; ++l) at(throughfall, mtile(1, land_index(l)) + n - 1) = tot_tfall_surft(l, n);
  }
  });
}

namespace {

double* opt(kcap::Record& r, const char* name) {
  kcap::Array& a = r.get(name);
  return a.count() <= 1 ? nullptr : a.r8();
}

#ifdef KOKKOS_ENABLE_CUDA
// 8-byte words per column of the interleaved arena: the arrays over the tiles, plant types, soil and snow layers, counted generously
// (LFRIC_MDEV_PEAK prints the use; an arena that runs out stops the kernel).
std::size_t jules_extra_words() {
  const std::size_t tiles = jules_surface_types_mod::ntype + 4, pft = jules_surface_types_mod::npft, soil = jules_soil_mod::sm_levels + 1,
                    snow = jules_snow_mod::nsmax + 1;
  return 48 * tiles + 8 * pft + 96 * soil + 8 * tiles * snow + 32 * snow + 512;
}

// Runs the columns on the device; false when this call needs the host code: an option the host code refuses
// (extradev_host::device_options_ok, generated with the device copy: tools/gen_surface_extra_device.py stops when a refusal has no
// condition there). Whether the domain has land and soil points is counted here for the whole domain, as the host code does.
bool run_device(kcap::Record& r) {
  using devrun::DeviceTiming;
  const int ncells = r.i4s("ncell_2d_no_halos");
  const extradev_host::DomainPoints points =
      extradev_host::domain_points(ncells, r.r8("tile_fraction_data"), r.r8("soil_moist_sat_data"), r.i4("map_ads2_tile_fraction"),
                                   r.i4s("ndf_ads2_tile_fraction"), r.i4("map_ads1_ls_rain"), r.i4s("ndf_ads1_ls_rain"));
  if (points.land == 0) return true;  // (as jules_extra_code: no output changes)
  if (!extradev_host::device_options_ok() || !extradev_host::tables_fit()) return false;
  // LFRIC_SURFACE_EXTRA_TIMING=1: the split of the time (support/device_run.hpp); LFRIC_SURFACE_EXTRA_STAGE=0: the managed fields in place
  static DeviceTiming timing("jules_extra", "LFRIC_SURFACE_EXTRA_TIMING");
  static const bool staged = !devrun::environment_is("LFRIC_SURFACE_EXTRA_STAGE", '0');
  timing.start(ncells);
  extradev::JulesExtraDevice f;
  devrun::DeviceArrays arrays(r, staged);
  extradev::bind_arguments(r, arrays, f);
  f.soil_pts_domain = points.soil ? 1 : 0;
  arrays.upload();
  timing.mark(DeviceTiming::upload, true);
  extradev::upload(Kokkos::DefaultExecutionSpace().cuda_stream());
  devrun::launch_columns("jules_extra", f, arrays, timing, ncells, jules_extra_words());
  return true;
}
#endif  // KOKKOS_ENABLE_CUDA

void run(kcap::Record& r, const kcap::Context& ctx) {
  const lfric::NamelistFile& nml = ctx.config;
  planet_constants_mod::init(nml);
  jules_control_init_mod::init(nml);
  timestep_mod::init(nml);
  jules_science_fixes_mod::init();
  physiol_init(nml);
  jules_surface_mod::init_explicit(nml);
  jules_surface_mod::init_land_ice(nml);
  jules_surface_mod::init_tiles(nml);
  jules_surface_types_mod::init_albedo(nml);
  jules_snow_mod::init_canopy_snow(nml);
  jules_snow_mod::init_snow(nml);
  jules_snow_mod::init_albedo(nml);
  jules_hydrology_mod::init_hydrology(nml);
  jules_soil_mod::init_soil(nml);
  pftparm::init_infil(nml);
  nvegparm::init_infil(nml);
  jules_urban_mod::init(nml);
#ifdef KOKKOS_ENABLE_CUDA
  // Opt-in (LFRIC_SURFACE_EXTRA_DEVICE=1): not built, tested or timed yet (JOURNAL 2026-12-22), so the host is the default.
  static const bool want_device = devrun::environment_is("LFRIC_SURFACE_EXTRA_DEVICE", '1');
  if (want_device && devphys::enabled() && run_device(r)) return;
  if (want_device && std::getenv("LFRIC_MDEV_PEAK"))
    std::fprintf(stderr, "jules_extra device: host fallback (enabled=%d)\n", int(devphys::enabled()));
#endif
  jules_extra_code(
      r.i4s("nlayers_ls_rain"),
      r.i4s("ncell_2d_no_halos"),
      r.r8("ls_rain_data"),
      r.r8("conv_rain_data"),
      r.r8("ls_snow_data"),
      r.r8("conv_snow_data"),
      r.r8("ls_graup_data"),
      r.r8("lsca_2d_data"),
      r.r8("cca_2d_data"),
      r.r8("tile_fraction_data"),
      r.r8("leaf_area_index_data"),
      r.r8("canopy_height_data"),
      r.r8("snow_unload_rate_data"),
      r.r8("soil_moist_wilt_data"),
      r.r8("soil_moist_crit_data"),
      r.r8("soil_moist_sat_data"),
      r.r8("soil_cond_sat_data"),
      r.r8("soil_thermal_cap_data"),
      r.r8("soil_thermal_cond_data"),
      r.r8("soil_suction_sat_data"),
      r.r8("clapp_horn_b_data"),
      r.r8("soil_roughness_data"),
      r.r8("mean_topog_index_data"),
      r.r8("a_sat_frac_data"),
      r.r8("c_sat_frac_data"),
      r.r8("a_wet_frac_data"),
      r.r8("c_wet_frac_data"),
      r.r8("tile_temperature_data"),
      r.r8("net_prim_prod_data"),
      r.r8("snowice_sublimation_data"),
      r.r8("surf_heat_flux_data"),
      r.r8("inland_basin_flow_data"),
      r.r8("canopy_evap_data"),
      r.r8("water_extraction_data"),
      r.r8("thermal_cond_wet_soil_data"),
      r.r8("urbztm_data"),
      r.r8("soil_temperature_data"),
      r.r8("soil_moisture_data"),
      r.r8("unfrozen_soil_moisture_data"),
      r.r8("frozen_soil_moisture_data"),
      r.r8("canopy_water_data"),
      r.r8("tile_snow_mass_data"),
      r.r8("tile_snow_rgrain_data"),
      r.i4("n_snow_layers_data"),
      r.r8("snow_depth_data"),
      r.r8("snow_under_canopy_data"),
      r.r8("snowpack_density_data"),
      r.r8("snow_layer_thickness_data"),
      r.r8("snow_layer_ice_mass_data"),
      r.r8("snow_layer_liq_mass_data"),
      r.r8("snow_layer_temp_data"),
      r.r8("snow_layer_rgrain_data"),
      r.r8("snowice_melt_data"),
      r.r8("soil_sat_frac_data"),
      r.r8("water_table_data"),
      r.r8("wetness_under_soil_data"),
      r.r8("surface_runoff_data"),
      r.r8("sub_surface_runoff_data"),
      opt(r, "soil_moisture_content_data"),
      opt(r, "grid_snow_mass_data"),
      opt(r, "throughfall_data"),
      r.i4s("ndf_ads1_ls_rain"),
      r.i4s("undf_ads1_ls_rain"),
      r.i4("map_ads1_ls_rain"),
      r.i4s("ndf_ads2_tile_fraction"),
      r.i4s("undf_ads2_tile_fraction"),
      r.i4("map_ads2_tile_fraction"),
      r.i4s("ndf_ads3_leaf_area_index"),
      r.i4s("undf_ads3_leaf_area_index"),
      r.i4("map_ads3_leaf_area_index"),
      r.i4s("ndf_a4_wr_en"),
      r.i4s("undf_a4_wr_en"),
      r.i4("map_a4_wr_en"),
      r.i4s("ndf_a5_sw_lr_ts"),
      r.i4s("undf_a5_sw_lr_ts"),
      r.i4("map_a5_sw_lr_ts"));
}

}  // namespace

LFRIC_KCAP_KERNEL("jules_extra", run);

}  // namespace lfric::physics
