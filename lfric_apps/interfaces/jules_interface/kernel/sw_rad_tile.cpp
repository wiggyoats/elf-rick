// sw_rad_tile_kernel_mod: shortwave surface-tile albedos (land, open sea and sea ice).
#include "interfaces/jules_interface/kernel/sw_rad_tile.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

#include "support/fortran.hpp"
#include "jules/jules_land_albedo_jls_mod.hpp"
#include "jules/jules_ssi_albedo_jls_mod.hpp"
#include "jules/sparm_jls.hpp"
#include "jules/tilepts_jls.hpp"
#include "jules/modules/jules_albedo_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "jules/modules/nvegparm_mod.hpp"
#include "jules/modules/pftparm_mod.hpp"
#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "interfaces/socrates_interface/socrates_setup.hpp"
#include "support/farray.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_radiation_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "support/column_chunks.hpp"
#include "support/device_mirror_cache.hpp"
#include "support/kcap.hpp"
#ifdef KOKKOS_ENABLE_CUDA
#include "interfaces/jules_interface/kernel/sw_rad_tile_device_gen.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#endif

namespace lfric::physics {

namespace {
bool l_urban2t_cfg = false;
}

void sw_rad_tile_code(int32_t /*nlayers*/, int32_t seg_len, double* tile_sw_direct_albedo,
                      double* tile_sw_diffuse_albedo, const double* tile_fraction, const double* leaf_area_index,
                      const double* canopy_height, const double* sd_orog_2d, const double* soil_albedo,
                      const double* /*soil_roughness*/, const double* albedo_obs_vis,
                      const double* albedo_obs_nir, double* albedo_obs_scaling,
                      const double* tile_temperature, const double* tile_snow_mass,
                      const double* tile_snow_rgrain, const double* snow_depth,
                      const double* snowpack_density, const double* snow_soot, const double* chloro_sea,
                      const double* sea_ice_thickness, const double* melt_pond_fraction,
                      const double* melt_pond_depth, double* sea_ice_pensolar_frac_direct,
                      double* sea_ice_pensolar_frac_diffuse, const double* u_in_w3, const double* v_in_w3,
                      const double* dz_wth, const double* z0msea, const double* cos_zenith_angle_rts,
                      const double* urbhwr, const double* /*urbztm*/, const double* urbalbwl,
                      const double* urbalbrd, int32_t n_band, int32_t ndf_sw_tile, int32_t /*undf_sw_tile*/,
                      const int32_t* map_sw_tile, int32_t ndf_tile, int32_t /*undf_tile*/, const int32_t* map_tile,
                      int32_t ndf_pft, int32_t /*undf_pft*/, const int32_t* map_pft, int32_t ndf_2d,
                      int32_t /*undf_2d*/, const int32_t* map_2d, int32_t ndf_scal, int32_t /*undf_scal*/,
                      const int32_t* map_scal, int32_t ndf_sice, int32_t /*undf_sice*/,
                      const int32_t* map_sice, int32_t ndf_w3, int32_t /*undf_w3*/, const int32_t* map_w3,
                      int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth,
                      const std::vector<double>& wavelength_short, const std::vector<double>& wavelength_long,
                      const std::vector<double>& weight_blue) {
  using namespace jules_control_init_mod;
  namespace st = jules_surface_types_mod;
  const int nice = jules_sea_seaice_mod::nice;
  const int nice_use = nice;
  const int npft = st::npft, ntype = st::ntype, ice = st::ice;
  const bool l_albedo_obs = jules_radiation_mod::l_albedo_obs;

  // Fortran 2-D map(ndf, seg_len): map(1, i)
  auto m_tile = [&](int i) { return map_tile[std::size_t(i - 1) * ndf_tile]; };
  auto m_pft = [&](int i) { return map_pft[std::size_t(i - 1) * ndf_pft]; };
  auto m_sw = [&](int i) { return map_sw_tile[std::size_t(i - 1) * ndf_sw_tile]; };
  auto m_2d = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d]; };
  auto m_scal = [&](int i) { return map_scal[std::size_t(i - 1) * ndf_scal]; };
  auto m_sice = [&](int i) { return map_sice[std::size_t(i - 1) * ndf_sice]; };
  auto m_w3 = [&](int i) { return map_w3[std::size_t(i - 1) * ndf_w3]; };
  auto m_wth = [&](int i) { return map_wth[std::size_t(i - 1) * ndf_wth]; };

  A1<double> flandg(1, seg_len, 0.0), ws_10m_sea(1, seg_len, 0.0), chloro(1, seg_len, 0.0),
      ice_fract_ij(1, seg_len, 0.0), tstar_ij(1, seg_len, 0.0), cosz_ij(1, seg_len, 0.0), soot_ij(1, seg_len, 0.0);
  A1<int> ssi_index(1, seg_len, 0), sea_index(1, seg_len, 0), sice_pts_ncat(1, nice_use, 0), reverse_land_index(1, seg_len, 0);
  A2<double> ice_fract_ncat_sicat(1, seg_len, 1, nice, 0.0), sice_frac_ncat(1, seg_len, 1, nice, 0.0),
      tstar_sice_sicat(1, seg_len, 1, nice_use, 0.0), snow_mass_sea_sicat(1, seg_len, 1, nice_use, 0.0);
  A2<int> sice_index_ncat(1, seg_len, 1, nice, 0);
  A1<double> sea_ice_albedo(1, seg_len * 4, 0.0), open_sea_albedo(1, seg_len * 2 * n_band, 0.0);
  A3<double> alb_sicat(1, seg_len, 1, nice_use, 1, 4, 0.0), penabs_rad_frac(1, seg_len, 1, nice_use, 1, 4, 0.0);

  int land_field = 0;
  for (int i = 1; i <= seg_len; ++i) {
    flandg(i) = 0.0;
    for (int n = 1; n <= n_land_tile; ++n) flandg(i) = flandg(i) + tile_fraction[m_tile(i) + n - 2];
    if (flandg(i) > 0.0) land_field = land_field + 1;
  }
  const int lf = std::max(land_field, 1);
  A1<int> land_index(1, lf, 0);
  int l = 0;
  for (int i = 1; i <= seg_len; ++i)
    if (flandg(i) > 0.0) {
      l = l + 1;
      land_index(l) = i;
      reverse_land_index(i) = l;
    }

  for (int i = 1; i <= seg_len; ++i) {
    ice_fract_ij(i) = 0.0;
    for (int n = first_sea_ice_tile; n <= first_sea_ice_tile + n_sea_ice_tile - 1; ++n) {
      const int i_sice = n - first_sea_ice_tile + 1;
      ice_fract_ij(i) = ice_fract_ij(i) + tile_fraction[m_tile(i) + n - 2];
      ice_fract_ncat_sicat(i, i_sice) = tile_fraction[m_tile(i) + n - 2];
    }
    if (tile_fraction[m_tile(i) + first_sea_tile - 2] == 0.0 && ice_fract_ij(i) == 0.0) flandg(i) = 1.0;
    if (ice_fract_ij(i) > 0.0) {
      ice_fract_ij(i) = ice_fract_ij(i) / (1.0 - flandg(i));
      for (int n = 1; n <= n_sea_ice_tile; ++n) ice_fract_ncat_sicat(i, n) = ice_fract_ncat_sicat(i, n) / (1.0 - flandg(i));
    }
  }

  A1<double> fland(1, lf, 0.0);
  A2<double> frac_surft(1, lf, 1, ntype, 0.0), snow_surft(1, lf, 1, n_land_tile, 0.0), tstar_surft(1, lf, 1, n_land_tile, 0.0);
  std::unique_ptr<bool[]> l_lice_point_a(new bool[lf]()), l_lice_surft_a(new bool[ntype]());
  V1<bool> l_lice_point{l_lice_point_a.get(), 1}, l_lice_surft{l_lice_surft_a.get(), 1};
  for (l = 1; l <= land_field; ++l) {
    fland(l) = flandg(land_index(l));
    for (int n = 1; n <= n_land_tile; ++n)
      frac_surft(l, n) = tile_fraction[m_tile(land_index(l)) + n - 2] / fland(l);
    if (frac_surft(l, ice) > 0.0) l_lice_point(l) = true;
  }
  A1<int> surft_pts(1, ntype, 0);
  A2<int> surft_index(1, lf, 1, ntype, 0);
  tilepts(land_field, frac_surft, surft_pts, surft_index, l_lice_point, l_lice_surft);

  for (l = 1; l <= land_field; ++l)
    for (int n = 1; n <= n_land_tile; ++n) tstar_surft(l, n) = tile_temperature[m_tile(land_index(l)) + n - 2];
  for (int i = 1; i <= seg_len; ++i) tstar_ij(i) = tile_temperature[m_tile(i) + first_sea_tile - 2];
  for (int i = 1; i <= seg_len; ++i)
    if (ice_fract_ij(i) > 0.0)
      for (int n = first_sea_ice_tile; n <= first_sea_ice_tile + n_sea_ice_tile - 1; ++n)
        tstar_sice_sicat(i, n - first_sea_ice_tile + 1) = tile_temperature[m_tile(i) + n - 2];

  for (int i = 1; i <= seg_len; ++i)
    if (flandg(i) < 1.0) ssi_index(i) = i;
  int sea_pts = 0;
  for (int i = 1; i <= seg_len; ++i)
    if (ssi_index(i) > 0)
      if (ice_fract_ij(i) < 1.0) {
        sea_pts = sea_pts + 1;
        sea_index(sea_pts) = i;
      }
  for (int i = 1; i <= seg_len; ++i)
    for (int n = 1; n <= nice_use; ++n)
      if (ssi_index(i) > 0 && ice_fract_ncat_sicat(i, n) > 0.0) {
        sice_pts_ncat(n) = sice_pts_ncat(n) + 1;
        sice_index_ncat(sice_pts_ncat(n), n) = i;
        sice_frac_ncat(i, n) = ice_fract_ncat_sicat(i, n);
      }
  // (di_ncat_sicat, pond_frac_cat_sicat and pond_depth_cat_sicat only enter the CICE-style sea-ice albedo)
  (void)sea_ice_thickness;
  (void)melt_pond_fraction;
  (void)melt_pond_depth;

  A2<double> lai_pft(1, lf, 1, npft, 0.0), canht_pft(1, lf, 1, npft, 0.0), albsoil_soilt(1, lf, 1, 1, 0.0);
  A1<double> ho2r2_orog_gb(1, lf, 0.0), soot_gb(1, lf, 0.0), cosz_gb(1, lf, 0.0), albwl_gb(1, lf, 0.0),
      albrd_gb(1, lf, 0.0), hwr_gb(1, lf, 0.0);
  for (l = 1; l <= land_field; ++l) {
    for (int n = 1; n <= npft; ++n) {
      lai_pft(l, n) = leaf_area_index[m_pft(land_index(l)) + n - 2];
      canht_pft(l, n) = canopy_height[m_pft(land_index(l)) + n - 2];
    }
    albsoil_soilt(l, 1) = soil_albedo[m_2d(land_index(l)) - 1];
    ho2r2_orog_gb(l) = sd_orog_2d[m_2d(land_index(l)) - 1];
  }
  if (l_urban2t_cfg)
    for (l = 1; l <= land_field; ++l) {
      hwr_gb(l) = urbhwr[m_2d(land_index(l)) - 1];
      albwl_gb(l) = urbalbwl[m_2d(land_index(l)) - 1];
      albrd_gb(l) = urbalbrd[m_2d(land_index(l)) - 1];
    }
  for (int i = 1; i <= seg_len; ++i) cosz_ij(i) = cos_zenith_angle_rts[m_2d(i) - 1];
  for (int i = 1; i <= seg_len; ++i) {
    ws_10m_sea(i) = std::sqrt(fipow(u_in_w3[m_w3(i) - 1], 2) + fipow(v_in_w3[m_w3(i) - 1], 2)) *
                    std::log(10.0 / z0msea[m_2d(i) - 1]) / std::log((dz_wth[m_wth(i) - 1]) / z0msea[m_2d(i) - 1]);
    chloro(i) = chloro_sea[m_2d(i) - 1];
  }
  A2<double> rgrain_surft(1, lf, 1, n_land_tile, 0.0), snowdepth_surft(1, lf, 1, n_land_tile, 0.0),
      rho_snow_grnd_surft(1, lf, 1, n_land_tile, 0.0);
  for (l = 1; l <= land_field; ++l)
    for (int n = 1; n <= n_land_tile; ++n) {
      snow_surft(l, n) = tile_snow_mass[m_tile(land_index(l)) + n - 2];
      rgrain_surft(l, n) = tile_snow_rgrain[m_tile(land_index(l)) + n - 2];
      snowdepth_surft(l, n) = snow_depth[m_tile(land_index(l)) + n - 2];
      rho_snow_grnd_surft(l, n) = snowpack_density[m_tile(land_index(l)) + n - 2];
    }
  for (int i = 1; i <= seg_len; ++i) {
    for (int n = first_sea_ice_tile; n <= first_sea_ice_tile + n_sea_ice_tile - 1; ++n)
      snow_mass_sea_sicat(i, n - first_sea_ice_tile + 1) = tile_snow_mass[m_tile(i) + n - 2];
    soot_ij(i) = snow_soot[m_2d(i) - 1];
  }

  // surf_couple_radiation: jules_land_albedo (jules lsm), then jules_ssi_albedo
  for (l = 1; l <= land_field; ++l) {
    const int i = land_index(l);
    soot_gb(l) = soot_ij(i);
    cosz_gb(l) = cosz_ij(i);
  }
  // Observed albedo
  A1<double> albobs_vis_gb(1, lf, 0.0), albobs_nir_gb(1, lf, 0.0);
  A3<double> albobs_scaling_surft(1, lf, 1, ntype, 1, 2, 0.0);
  if (l_albedo_obs)
    for (l = 1; l <= land_field; ++l) {
      albobs_vis_gb(l) = albedo_obs_vis[m_2d(land_index(l)) - 1];
      albobs_nir_gb(l) = albedo_obs_nir[m_2d(land_index(l)) - 1];
    }
  A3<double> alb_surft(1, lf, 1, n_land_tile, 1, 4, 0.0);
  A2<double> land_albedo_ij(1, seg_len, 1, 4, 0.0), snowdep_surft(1, lf, 1, n_land_tile, 0.0);
  if (land_field > 0)
    jules_land_albedo(seg_len, land_field, n_land_tile, land_index, surft_pts, surft_index, albsoil_soilt, cosz_gb,
                      soot_gb, ho2r2_orog_gb, lai_pft, canht_pft, rgrain_surft, snow_surft, frac_surft, alb_surft,
                      land_albedo_ij, snowdep_surft, albwl_gb, albrd_gb, hwr_gb, l_lice_point, snowdepth_surft,
                      rho_snow_grnd_surft, albobs_vis_gb, albobs_nir_gb, albobs_scaling_surft);

  jules_ssi_albedo(flandg.v.data(), ice_fract_ij.v.data(), tstar_ij.v.data(), tstar_sice_sicat.v.data(),
                   cosz_ij.v.data(), ws_10m_sea.v.data(), chloro.v.data(), seg_len, n_band, n_band, nice, nice_use,
                   wavelength_short.data(), wavelength_long.data(), sea_ice_albedo.v.data(), open_sea_albedo.v.data(),
                   sea_index.v.data(), ssi_index.v.data(), sice_index_ncat.v.data(), sice_frac_ncat.v.data(),
                   sice_pts_ncat.v.data(), sea_pts, alb_sicat.v.data(), penabs_rad_frac.v.data());

  // open_sea_albedo(seg_len, 1, 2, n_band)
  auto osa = [&](int i, int j, int band) { return open_sea_albedo.v[(i - 1) + std::size_t(seg_len) * ((j - 1) + 2 * std::size_t(band - 1))]; };

  for (int i_band = 1; i_band <= n_band; ++i_band) {
    const double wb = weight_blue[i_band - 1];
    for (int n = 1; n <= n_land_tile; ++n) {
      const int df_rtile = n_surf_tile * (i_band - 1) + n;
      for (int i = 1; i <= seg_len; ++i) {
        const int r1 = m_tile(i) + n - 1;
        const int r2 = m_sw(i) + df_rtile - 1;
        const int ll = reverse_land_index(i);
        if (tile_fraction[r1 - 1] > 0.0) {
          tile_sw_direct_albedo[r2 - 1] = wb * alb_surft(ll, n, 1) + (1.0 - wb) * alb_surft(ll, n, 3);
          tile_sw_diffuse_albedo[r2 - 1] = wb * alb_surft(ll, n, 2) + (1.0 - wb) * alb_surft(ll, n, 4);
        } else {
          tile_sw_direct_albedo[r2 - 1] = 0.0;
          tile_sw_diffuse_albedo[r2 - 1] = 0.0;
        }
      }
    }

    for (int n = first_sea_tile; n <= first_sea_tile + n_sea_tile - 1; ++n) {
      const int df_rtile = n_surf_tile * (i_band - 1) + n;
      for (int i = 1; i <= seg_len; ++i) {
        const int r1 = m_tile(i) + n - 1;
        const int r2 = m_sw(i) + df_rtile - 1;
        if (tile_fraction[r1 - 1] > 0.0) {
          tile_sw_direct_albedo[r2 - 1] = osa(i, 1, i_band);
          tile_sw_diffuse_albedo[r2 - 1] = osa(i, 2, i_band);
        } else {
          tile_sw_direct_albedo[r2 - 1] = 0.0;
          tile_sw_diffuse_albedo[r2 - 1] = 0.0;
        }
      }
    }

    for (int n = first_sea_ice_tile; n <= first_sea_ice_tile + n_sea_ice_tile - 1; ++n) {
      const int df_rtile = n_surf_tile * (i_band - 1) + n;
      const int i_sice = n - first_sea_ice_tile + 1;
      for (int i = 1; i <= seg_len; ++i) {
        const int r1 = m_tile(i) + n - 1;
        const int r2 = m_sw(i) + df_rtile - 1;
        const int r3 = m_sice(i) + i_sice - 1;
        if (tile_fraction[r1 - 1] > 0.0) {
          tile_sw_direct_albedo[r2 - 1] = wb * alb_sicat(i, i_sice, 1) + (1.0 - wb) * alb_sicat(i, i_sice, 3);
          tile_sw_diffuse_albedo[r2 - 1] = wb * alb_sicat(i, i_sice, 2) + (1.0 - wb) * alb_sicat(i, i_sice, 4);
          sea_ice_pensolar_frac_direct[r3 - 1] = penabs_rad_frac(i, i_sice, 1);
          sea_ice_pensolar_frac_diffuse[r3 - 1] = penabs_rad_frac(i, i_sice, 2);
        } else {
          tile_sw_direct_albedo[r2 - 1] = 0.0;
          tile_sw_diffuse_albedo[r2 - 1] = 0.0;
          sea_ice_pensolar_frac_direct[r3 - 1] = 0.0;
          sea_ice_pensolar_frac_diffuse[r3 - 1] = 0.0;
        }
      }
    }
  }
  // Scaling factors needed for use in surface exchange code
  if (l_albedo_obs) {
    // (rad_nband = 2 with l_spec_albedo)
    for (int i_band = 1; i_band <= 2; ++i_band)
      for (int n = 1; n <= n_land_tile; ++n) {
        const int df_rtile = n_land_tile * (i_band - 1) + n - 1;
        for (l = 1; l <= land_field; ++l)
          if (fland(l) > 0.0) albedo_obs_scaling[m_scal(land_index(l)) + df_rtile - 1] = albobs_scaling_surft(l, n, i_band);
      }
  }
}

#ifdef KOKKOS_ENABLE_CUDA
namespace {

// The refusals of the Jin et al. (2011) sea albedo that depend on the values, for the bands and columns of this call
// (jin11_osa_mod.cpp: Jin11_check_inputs, Jin11_osa, Jin11_lin_interp_real, Jin11_get_r0). All the columns are tested, also
// those without sea.
bool jin11_values_ok(kcap::Record& r, const int seg_len, const std::vector<double>& wl_short,
                     const std::vector<double>& wl_long) {
  namespace tab = bdev_sw::jin11_host;
  constexpr int n_band_subsample = 50;
  for (std::size_t b = 0; b < wl_short.size(); ++b) {
    if (!(wl_short[b] >= 0.0 && wl_long[b] >= 0.0)) return false;
    const double wl_incr = (wl_long[b] - wl_short[b]) / (n_band_subsample - 1);
    for (int iwl = 1; iwl <= n_band_subsample; ++iwl) {
      double w = wl_short[b] + wl_incr * (iwl - 1);
      if (w < 2.0e-8) w = 2.0e-8;
      else if (w > 5.0e-6) w = 5.0e-6;
      const double nm = w * 1.0e9;  // (the ends of the look-up tables)
      if (!(w <= tab::wl_lu[400] && nm <= tab::wl_chlabs[37] && nm <= tab::wl_aw[127] && nm <= tab::wl_bw[61])) return false;
    }
  }
  const int32_t ndf = r.i4s("ndf_ads4_sd_orog");
  const int32_t* map = r.i4("map_ads4_sd_orog");
  const double* cosz = r.r8("cos_zenith_angle_rts_data");
  const double* chloro = r.r8("chloro_sea_data");
  const double to_mgm3 = jules_science_fixes_mod::l_fix_osa_chloro ? 1.0e6 : 1.0e3;
  for (int i = 0; i < seg_len; ++i) {
    const int32_t k = map[std::size_t(i) * ndf] - 1;
    if (!(cosz[k] >= 0.0 && cosz[k] <= 1.0)) return false;
    if (jules_radiation_mod::l_sea_alb_var_chl && !(std::min(chloro[k], 100.0e-3) * to_mgm3 <= 630.9)) return false;
  }
  return true;
}

// True when the device copy runs this call. Every refusal of the host call tree is a trap in the device copy, so each has
// its condition here and the host code, which refuses by name, gets those calls. A new refusal in one of the files of the
// sw_rad_tile target of tools/gen_bl_device.py needs its condition here.
bool device_options_ok(kcap::Record& r, const int seg_len, const std::vector<double>& wl_short,
                       const std::vector<double>& wl_long) {
  using namespace jules_radiation_mod;
  namespace st = jules_surface_types_mod;
  // cut out of the device copy: the urban canyon albedo and the perturbed leaf parameters (albpft)
  if (l_urban2t_cfg || stochastic_physics_run_mod::l_rp2) return false;
  for (const bool b : jules_urban_mod::l_moruses_albedo_surft)
    if (b) return false;
  // jules_land_albedo (albpft's own refusals are of l_albedo_obs without l_spec_albedo and of an albpft_call it never makes)
  if (!l_spec_albedo || !l_embedded_snow || jules_surface_mod::l_flake_model || jules_surface_mod::l_elev_land_ice) return false;
  // tilepts: the device copy has no elevated ice or rock tiles
  for (const auto* v : {&st::elev_ice, &st::elev_rock})
    for (const int n : *v)
      if (n >= 1 && n <= st::ntype) return false;
  if (!bdev_sw::fits()) return false;
  // jules_ssi_albedo and Jin11_osa
  if (i_sea_alb_method != 2 && i_sea_alb_method != 3 && i_sea_alb_method != 4) return false;
  if (i_sea_alb_method == 3 && (!l_spec_sea_alb || !jin11_values_ok(r, seg_len, wl_short, wl_long))) return false;
  return true;
}

// Bytes of arena per column: the Jin sea albedo (50 wavelengths a band and differences of a 401-entry table) and the work
// arrays of the tiles.
std::size_t arena_bytes(const int n_band, const int ntype) { return 65536 + std::size_t(4096) * (n_band + ntype); }

// Runs the columns on the device; false when this call needs the host code.
bool run_device(kcap::Record& r, const NamelistFile& nml, const int seg_len, const int32_t n_band, const std::string& a_dir,
                const std::string& a_dif, const std::string& a1, const std::vector<double>& wl_short,
                const std::vector<double>& wl_long, const std::vector<double>& w_blue) {
  if (!device_options_ok(r, seg_len, wl_short, wl_long)) return false;
  if (seg_len < 1) return true;
  devphys::MirrorSet m(r, true);
  bdev_sw::SwRadTileColumns f;
  f.tile_sw_direct_albedo = m(a_dir + "_data");
  f.tile_sw_diffuse_albedo = m(a_dif + "_data");
  f.tile_fraction = m("tile_fraction_data");
  f.leaf_area_index = m("leaf_area_index_data");
  f.canopy_height = m("canopy_height_data");
  f.sd_orog_2d = m("sd_orog_data");
  f.soil_albedo = m("soil_albedo_data");
  f.albedo_obs_vis = m("albedo_obs_vis_data");
  f.albedo_obs_nir = m("albedo_obs_nir_data");
  f.albedo_obs_scaling = m("albedo_obs_scaling_data");
  f.tile_temperature = m("tile_temperature_data");
  f.tile_snow_mass = m("tile_snow_mass_data");
  f.tile_snow_rgrain = m("tile_snow_rgrain_data");
  f.snow_depth = m("snow_depth_data");
  f.snowpack_density = m("snowpack_density_data");
  f.snow_soot = m("snow_soot_data");
  f.chloro_sea = m("chloro_sea_data");
  // (not read: sea_ice_thickness, melt_pond_fraction, melt_pond_depth and, without l_urban2t, urbhwr, urbalbwl, urbalbrd)
  f.sea_ice_pensolar_frac_direct = m("sea_ice_pensolar_frac_direct_data");
  f.sea_ice_pensolar_frac_diffuse = m("sea_ice_pensolar_frac_diffuse_data");
  f.u_in_w3 = m("u_in_w3_data");
  f.v_in_w3 = m("v_in_w3_data");
  f.dz_wth = m("dz_wth_data");
  f.z0msea = m("z0msea_data");
  f.cos_zenith_angle_rts = m("cos_zenith_angle_rts_data");
  f.n_band = n_band;
  f.ndf_sw_tile = r.i4s("ndf_" + a1);
  f.map_sw_tile = m("map_" + a1);
  f.ndf_tile = r.i4s("ndf_ads2_tile_fraction");
  f.map_tile = m("map_ads2_tile_fraction");
  f.ndf_pft = r.i4s("ndf_ads3_leaf_area_index");
  f.map_pft = m("map_ads3_leaf_area_index");
  f.ndf_2d = r.i4s("ndf_ads4_sd_orog");
  f.map_2d = m("map_ads4_sd_orog");
  f.ndf_scal = r.i4s("ndf_a5_ao_os_sg");
  f.map_scal = m("map_a5_ao_os_sg");
  f.ndf_sice = r.i4s("ndf_a6_sa_ie_ts");
  f.map_sice = m("map_a6_sa_ie_ts");
  f.ndf_w3 = r.i4s("ndf_w3");
  f.map_w3 = m("map_w3");
  f.ndf_wth = r.i4s("ndf_wtheta");
  f.map_wth = m("map_wtheta");
  f.wavelength_short = m.table("sw_rad_tile wavelength_short", wl_short);
  f.wavelength_long = m.table("sw_rad_tile wavelength_long", wl_long);
  f.weight_blue = m.table("sw_rad_tile weight_blue", w_blue);
  // jules_ssi_albedo_jls_mod.cpp keeps these to itself: read as its jules_ssi_albedo_init does
  bdev_sw::Params prm;
  prm.alpham = nml.raw("jules_sea_seaice", "alpham") ? nml.get_real("jules_sea_seaice", "alpham") : 0.5;
  prm.alphac = nml.raw("jules_sea_seaice", "alphac") ? nml.get_real("jules_sea_seaice", "alphac") : 0.8;
  prm.dtice = nml.get_real("jules_sea_seaice", "dtice");
  bdev_sw::upload(Kokkos::DefaultExecutionSpace().cuda_stream(), true, prm);
  devphys::launch_columns(f, seg_len, arena_bytes(n_band, jules_surface_types_mod::ntype), true, 0, "sw_rad_tile");
  m.finish();
  return true;
}

}  // namespace
#endif  // KOKKOS_ENABLE_CUDA

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  if (ctx.config.get_string("section_choice", "surface") != "jules")
    throw std::runtime_error("sw_rad_tile: surface scheme other than jules not ported");
  // Two call sites: the radiation-timestep one (sw spectrum) and the increment one (swinc spectrum, with its own
  // argument names in the record).
  const bool inc = !r.has("n_sw_band");
  const std::string sfx = inc ? "inc" : "";
  jules_control_init_mod::init(ctx.config);
  jules_radiation_mod::init(ctx.config);
  nvegparm::init(ctx.config);
  pftparm::init(ctx.config);
  jules_surface_types_mod::init(ctx.config);
  jules_surface_types_mod::init_albedo(ctx.config);
  jules_vegetation_mod::init(ctx.config);
  jules_snow_mod::init_canopy_snow(ctx.config);
  jules_surface_mod::init_veg(ctx.config);
  jules_surface_mod::init_tiles(ctx.config);
  nvegparm::init_albedo(ctx.config);
  pftparm::init_albedo(ctx.config);
  jules_snow_mod::init_albedo(ctx.config);
  jules_urban_mod::init_albedo(ctx.config);
  jules_ssi_albedo_init(ctx.config);
  l_urban2t_cfg = ctx.config.get_logical("jules_surface", "l_urban2t", false);

  socrates_setup::init(ctx.config, r.i4s("ncell_2d_no_halos"));
  const int32_t n_band = r.i4s(inc ? "n_swinc_band" : "n_sw_band");
  std::vector<double> wl_short(n_band), wl_long(n_band), w_blue(n_band);
  for (int b = 1; b <= n_band; ++b) {
    namespace si = socrates_init_mod;
    wl_short[b - 1] = inc ? si::swinc_wavelength_short(b) : si::sw_wavelength_short(b);
    wl_long[b - 1] = inc ? si::swinc_wavelength_long(b) : si::sw_wavelength_long(b);
    w_blue[b - 1] = inc ? si::swinc_weight_blue(b) : si::sw_weight_blue(b);
  }
  const std::string a_dir = "tile_sw" + sfx + "_direct_albedo", a_dif = "tile_sw" + sfx + "_diffuse_albedo";
  const std::string a1 = inc ? "a1_te_sc_dt_ao" : "a1_te_sw_dt_ao";

#ifdef KOKKOS_ENABLE_CUDA
  if (devphys::bl2_enabled() &&
      run_device(r, ctx.config, r.i4s("ncell_2d_no_halos"), n_band, a_dir, a_dif, a1, wl_short, wl_long, w_blue))
    return;
#endif

  // The columns are independent and the call tree writes no shared state, so the chunks of columns run in
  // parallel (support/column_chunks.hpp); the Fortran threads the column loops inside instead.
  for_column_chunks("sw_rad_tile_chunks", r.i4s("ncell_2d_no_halos"), [&](const int first, const int n) {
    sw_rad_tile_code(r.i4s("nlayers_" + a_dir), n, r.r8(a_dir + "_data"),
                     r.r8(a_dif + "_data"),
                     r.r8("tile_fraction_data"), r.r8("leaf_area_index_data"), r.r8("canopy_height_data"),
                     r.r8("sd_orog_data"), r.r8("soil_albedo_data"), r.r8("soil_roughness_data"),
                     r.r8("albedo_obs_vis_data"), r.r8("albedo_obs_nir_data"), r.r8("albedo_obs_scaling_data"),
                     r.r8("tile_temperature_data"), r.r8("tile_snow_mass_data"), r.r8("tile_snow_rgrain_data"),
                     r.r8("snow_depth_data"), r.r8("snowpack_density_data"), r.r8("snow_soot_data"),
                     r.r8("chloro_sea_data"), r.r8("sea_ice_thickness_data"), r.r8("melt_pond_fraction_data"),
                     r.r8("melt_pond_depth_data"), r.r8("sea_ice_pensolar_frac_direct_data"),
                     r.r8("sea_ice_pensolar_frac_diffuse_data"), r.r8("u_in_w3_data"), r.r8("v_in_w3_data"),
                     r.r8("dz_wth_data"), r.r8("z0msea_data"), r.r8("cos_zenith_angle_rts_data"),
                     r.r8("urbhwr_data"), r.r8("urbztm_data"), r.r8("urbalbwl_data"), r.r8("urbalbrd_data"), n_band,
                     r.i4s("ndf_" + a1), r.i4s("undf_" + a1), r.i4("map_" + a1) + first * r.i4s("ndf_" + a1),
                     r.i4s("ndf_ads2_tile_fraction"), r.i4s("undf_ads2_tile_fraction"), r.i4("map_ads2_tile_fraction") + first * r.i4s("ndf_ads2_tile_fraction"),
                     r.i4s("ndf_ads3_leaf_area_index"), r.i4s("undf_ads3_leaf_area_index"),
                     r.i4("map_ads3_leaf_area_index") + first * r.i4s("ndf_ads3_leaf_area_index"), r.i4s("ndf_ads4_sd_orog"), r.i4s("undf_ads4_sd_orog"),
                     r.i4("map_ads4_sd_orog") + first * r.i4s("ndf_ads4_sd_orog"), r.i4s("ndf_a5_ao_os_sg"), r.i4s("undf_a5_ao_os_sg"),
                     r.i4("map_a5_ao_os_sg") + first * r.i4s("ndf_a5_ao_os_sg"), r.i4s("ndf_a6_sa_ie_ts"), r.i4s("undf_a6_sa_ie_ts"),
                     r.i4("map_a6_sa_ie_ts") + first * r.i4s("ndf_a6_sa_ie_ts"), r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3") + first * r.i4s("ndf_w3"),
                     r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta") + first * r.i4s("ndf_wtheta"), wl_short, wl_long, w_blue);
  });
}

}  // namespace

LFRIC_KCAP_KERNEL("sw_rad_tile", run);
static const devphys::Bl2DeviceRegistrar sw_rad_tile_device_registrar("sw_rad_tile");  // LFRIC_BL2_DEVICE=1

}  // namespace lfric::physics
