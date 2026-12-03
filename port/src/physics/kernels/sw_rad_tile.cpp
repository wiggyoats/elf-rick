// sw_rad_tile_kernel_mod: shortwave surface-tile albedos. Ported for ocean columns (no land points, no sea
// ice); the land albedo (jules_land_albedo) and sea-ice albedo are not ported and throw when a land or
// sea-ice tile has a non-zero fraction.
#include "physics/kernels/sw_rad_tile.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/jules_ssi_albedo_jls_mod.hpp"
#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_radiation_mod.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/kcap.hpp"
#include "physics/socrates/spectral_bands.hpp"

namespace lfric::physics {

void sw_rad_tile_code(int32_t /*nlayers*/, int32_t seg_len, double* tile_sw_direct_albedo,
                      double* tile_sw_diffuse_albedo, const double* tile_fraction, const double* /*leaf_area_index*/,
                      const double* /*canopy_height*/, const double* /*sd_orog_2d*/, const double* /*soil_albedo*/,
                      const double* /*soil_roughness*/, const double* /*albedo_obs_vis*/,
                      const double* /*albedo_obs_nir*/, double* /*albedo_obs_scaling*/,
                      const double* /*tile_temperature*/, const double* /*tile_snow_mass*/,
                      const double* /*tile_snow_rgrain*/, const double* /*snow_depth*/,
                      const double* /*snowpack_density*/, const double* /*snow_soot*/, const double* chloro_sea,
                      const double* /*sea_ice_thickness*/, const double* /*melt_pond_fraction*/,
                      const double* /*melt_pond_depth*/, double* sea_ice_pensolar_frac_direct,
                      double* sea_ice_pensolar_frac_diffuse, const double* u_in_w3, const double* v_in_w3,
                      const double* dz_wth, const double* z0msea, const double* cos_zenith_angle_rts,
                      const double* /*urbhwr*/, const double* /*urbztm*/, const double* /*urbalbwl*/,
                      const double* /*urbalbrd*/, int32_t n_band, int32_t ndf_sw_tile, int32_t /*undf_sw_tile*/,
                      const int32_t* map_sw_tile, int32_t ndf_tile, int32_t /*undf_tile*/, const int32_t* map_tile,
                      int32_t /*ndf_pft*/, int32_t /*undf_pft*/, const int32_t* /*map_pft*/, int32_t ndf_2d,
                      int32_t /*undf_2d*/, const int32_t* map_2d, int32_t /*ndf_scal*/, int32_t /*undf_scal*/,
                      const int32_t* /*map_scal*/, int32_t ndf_sice, int32_t /*undf_sice*/,
                      const int32_t* map_sice, int32_t ndf_w3, int32_t /*undf_w3*/, const int32_t* map_w3,
                      int32_t ndf_wth, int32_t /*undf_wth*/, const int32_t* map_wth,
                      const std::vector<double>& wavelength_short, const std::vector<double>& wavelength_long) {
  using namespace jules_control_init_mod;
  const int nice = jules_sea_seaice_mod::nice;
  const int nice_use = nice;

  // Fortran 2-D map(ndf, seg_len): map(1, i)
  auto m_tile = [&](int i) { return map_tile[std::size_t(i - 1) * ndf_tile]; };
  auto m_sw = [&](int i) { return map_sw_tile[std::size_t(i - 1) * ndf_sw_tile]; };
  auto m_2d = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d]; };
  auto m_sice = [&](int i) { return map_sice[std::size_t(i - 1) * ndf_sice]; };
  auto m_w3 = [&](int i) { return map_w3[std::size_t(i - 1) * ndf_w3]; };
  auto m_wth = [&](int i) { return map_wth[std::size_t(i - 1) * ndf_wth]; };

  std::vector<double> flandg(seg_len), ws_10m_sea(seg_len), chloro(seg_len), ice_fract_ij(seg_len, 0.0);
  std::vector<int> ssi_index(seg_len, 0), sea_index(seg_len, 0), sice_pts_ncat(nice, 0);
  std::vector<double> sea_ice_albedo(std::size_t(seg_len) * 4), open_sea_albedo(std::size_t(seg_len) * 2 * n_band);
  std::vector<double> tstar_ij(seg_len, 0.0), alb_sicat(std::size_t(seg_len) * nice_use * 4),
      penabs_rad_frac(std::size_t(seg_len) * nice_use * 4);

  int land_field = 0;
  for (int i = 1; i <= seg_len; ++i) {
    flandg[i - 1] = 0.0;
    for (int n = 1; n <= n_land_tile; ++n) flandg[i - 1] = flandg[i - 1] + tile_fraction[m_tile(i) + n - 2];
    if (flandg[i - 1] > 0.0) land_field = land_field + 1;
  }
  if (land_field > 0) throw std::runtime_error("sw_rad_tile: land albedo (jules_land_albedo) not ported");

  for (int i = 1; i <= seg_len; ++i) {
    ice_fract_ij[i - 1] = 0.0;
    for (int n = first_sea_ice_tile; n <= first_sea_ice_tile + n_sea_ice_tile - 1; ++n)
      ice_fract_ij[i - 1] = ice_fract_ij[i - 1] + tile_fraction[m_tile(i) + n - 2];
    if (tile_fraction[m_tile(i) + first_sea_tile - 2] == 0.0 && ice_fract_ij[i - 1] == 0.0) flandg[i - 1] = 1.0;
    if (ice_fract_ij[i - 1] > 0.0) throw std::runtime_error("sw_rad_tile: sea-ice albedo not ported");
  }

  for (int i = 1; i <= seg_len; ++i)
    if (flandg[i - 1] < 1.0) ssi_index[i - 1] = i;

  int sea_pts = 0;
  for (int i = 1; i <= seg_len; ++i)
    if (ssi_index[i - 1] > 0)
      if (ice_fract_ij[i - 1] < 1.0) {
        sea_pts = sea_pts + 1;
        sea_index[sea_pts - 1] = i;
      }

  std::vector<double> cosz(seg_len);
  for (int i = 1; i <= seg_len; ++i) cosz[i - 1] = cos_zenith_angle_rts[m_2d(i) - 1];

  for (int i = 1; i <= seg_len; ++i) {
    ws_10m_sea[i - 1] = std::sqrt(fipow(u_in_w3[m_w3(i) - 1], 2) + fipow(v_in_w3[m_w3(i) - 1], 2)) *
                        std::log(10.0 / z0msea[m_2d(i) - 1]) / std::log((dz_wth[m_wth(i) - 1]) / z0msea[m_2d(i) - 1]);
    chloro[i - 1] = chloro_sea[m_2d(i) - 1];
  }

  // surf_couple_radiation: jules_land_albedo has no land points; jules_ssi_albedo
  jules_ssi_albedo(flandg.data(), ice_fract_ij.data(), tstar_ij.data(), cosz.data(), ws_10m_sea.data(),
                   chloro.data(), seg_len, n_band, n_band, nice, nice_use, wavelength_short.data(),
                   wavelength_long.data(), sea_ice_albedo.data(), open_sea_albedo.data(), sea_index.data(),
                   ssi_index.data(), sice_pts_ncat.data(), sea_pts, alb_sicat.data(), penabs_rad_frac.data());

  // open_sea_albedo(seg_len, 1, 2, n_band)
  auto osa = [&](int i, int j, int band) { return open_sea_albedo[(i - 1) + std::size_t(seg_len) * ((j - 1) + 2 * std::size_t(band - 1))]; };

  for (int i_band = 1; i_band <= n_band; ++i_band) {
    for (int n = 1; n <= n_land_tile; ++n) {
      const int df_rtile = n_surf_tile * (i_band - 1) + n;
      for (int i = 1; i <= seg_len; ++i) {
        const int r1 = m_tile(i) + n - 1;
        const int r2 = m_sw(i) + df_rtile - 1;
        if (tile_fraction[r1 - 1] > 0.0) throw std::runtime_error("sw_rad_tile: land albedo not ported");
        tile_sw_direct_albedo[r2 - 1] = 0.0;
        tile_sw_diffuse_albedo[r2 - 1] = 0.0;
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
        // (tile_fraction of the sea-ice tiles is zero here: sea-ice points threw above)
        tile_sw_direct_albedo[r2 - 1] = 0.0;
        tile_sw_diffuse_albedo[r2 - 1] = 0.0;
        sea_ice_pensolar_frac_direct[r3 - 1] = 0.0;
        sea_ice_pensolar_frac_diffuse[r3 - 1] = 0.0;
        (void)r1;
      }
    }
  }
  // l_albedo_obs: only land points are written, none here.
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  if (ctx.key != "sw_rad_tile.1")
    throw std::runtime_error("sw_rad_tile: only the full shortwave call (not the increment spectrum) is ported");
  if (ctx.config.get_logical("radiation", "l_inc_radstep", false))
    throw std::runtime_error("sw_rad_tile: l_inc_radstep not ported");
  if (ctx.config.get_string("section_choice", "surface") != "jules")
    throw std::runtime_error("sw_rad_tile: surface scheme other than jules not ported");
  jules_control_init_mod::init(ctx.config);
  jules_radiation_mod::init(ctx.config);

  const int32_t n_band = r.i4s("n_sw_band");
  std::vector<double> wl_short, wl_long;
  socrates::read_band_limits(ctx.config, "radiation", "spectral_file_sw", n_band, wl_short, wl_long);

  sw_rad_tile_code(r.i4s("nlayers_tile_sw_direct_albedo"), r.i4s("ncell_2d_no_halos"),
                   r.r8("tile_sw_direct_albedo_data"), r.r8("tile_sw_diffuse_albedo_data"),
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
                   r.i4s("ndf_a1_te_sw_dt_ao"), r.i4s("undf_a1_te_sw_dt_ao"), r.i4("map_a1_te_sw_dt_ao"),
                   r.i4s("ndf_ads2_tile_fraction"), r.i4s("undf_ads2_tile_fraction"), r.i4("map_ads2_tile_fraction"),
                   r.i4s("ndf_ads3_leaf_area_index"), r.i4s("undf_ads3_leaf_area_index"),
                   r.i4("map_ads3_leaf_area_index"), r.i4s("ndf_ads4_sd_orog"), r.i4s("undf_ads4_sd_orog"),
                   r.i4("map_ads4_sd_orog"), r.i4s("ndf_a5_ao_os_sg"), r.i4s("undf_a5_ao_os_sg"),
                   r.i4("map_a5_ao_os_sg"), r.i4s("ndf_a6_sa_ie_ts"), r.i4s("undf_a6_sa_ie_ts"),
                   r.i4("map_a6_sa_ie_ts"), r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3"),
                   r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"), wl_short, wl_long);
}

}  // namespace

LFRIC_KCAP_KERNEL("sw_rad_tile", run);

}  // namespace lfric::physics
