// lw_rad_tile_kernel_mod: LW surface tile albedos (grey and per band).
#include "physics/kernels/lw_rad_tile.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/kcap.hpp"
#include "physics/um/modules/surface_config_mod.hpp"

namespace lfric::physics {

namespace {
bool l_moruses_emissivity = false;  // jules_urban_config default
}

void lw_rad_tile_code(int32_t /*nlayers*/, int32_t seg_len, double* tile_lw_albedo, double* tile_lw_grey_albedo,
                      const double* /*tile_fraction*/, const double* /*tile_temperature*/, const double* tile_snow_mass,
                      const double* /*leaf_area_index*/, const double* /*canopy_height*/,
                      const double* /*soil_roughness*/, const double* /*urbztm*/, const double* /*urbemisc*/,
                      int32_t n_band, int32_t ndf_lw_tile, int32_t /*undf_lw_tile*/, const int32_t* map_lw_tile,
                      int32_t ndf_tile, int32_t /*undf_tile*/, const int32_t* map_tile, int32_t /*ndf_pft*/,
                      int32_t /*undf_pft*/, const int32_t* /*map_pft*/, int32_t /*ndf_2d*/, int32_t /*undf_2d*/,
                      const int32_t* /*map_2d*/) {
  namespace jc = jules_control_init_mod;
  namespace st = jules_surface_types_mod;
  namespace sc = surface_config_mod;
  const int n_surf_tile = jc::n_surf_tile, n_land_tile = jc::n_land_tile, n_sea_tile = jc::n_sea_tile,
            n_sea_ice_tile = jc::n_sea_ice_tile, first_sea_tile = jc::first_sea_tile,
            first_sea_ice_tile = jc::first_sea_ice_tile;
  const int npft = st::npft, ice = st::ice;
  const auto& emis_nvg = nvegparm::emis_nvg;
  const auto& emis_pft = pftparm::emis_pft;
  auto mt = [&](int i) { return map_tile[std::size_t(i - 1) * ndf_tile]; };  // map_tile(1,i)
  auto ml = [&](int i) { return map_lw_tile[std::size_t(i - 1) * ndf_lw_tile]; };  // map_lw_tile(1,i)

  // Include effect of snow on emissivity: first check if this is required
  bool update_required = false;
  for (int i = 1; i <= seg_len && !update_required; ++i)
    for (int n = 1; n <= n_land_tile; ++n)
      if (tile_snow_mass[mt(i) + n - 2] > 0.0) {
        update_required = true;
        break;
      }
  std::vector<double> snow_fac(std::size_t(seg_len) * n_land_tile, 0.0);  // snow_fac(i,n)
  auto SF = [&](int i, int n) -> double& { return snow_fac[(i - 1) + std::size_t(n - 1) * seg_len]; };
  if (update_required)
    throw std::runtime_error("lw_rad_tile_code: snow on land tiles (sparm, tilepts) not ported");

  // Recompute grey albedos for land tiles (snow could have melted)
  for (int n = 1; n <= npft; ++n)
    for (int i = 1; i <= seg_len; ++i)
      tile_lw_grey_albedo[mt(i) + n - 2] =
          1.0 - (emis_pft[n - 1] + (emis_nvg[ice - npft - 1] - emis_pft[n - 1]) * SF(i, n));
  for (int n = npft + 1; n <= n_land_tile; ++n) {
    if (l_moruses_emissivity)
      throw std::runtime_error("lw_rad_tile_code: l_moruses_emissivity not ported");
    for (int i = 1; i <= seg_len; ++i)
      tile_lw_grey_albedo[mt(i) + n - 2] =
          1.0 - (emis_nvg[n - npft - 1] + (emis_nvg[ice - npft - 1] - emis_nvg[n - npft - 1]) * SF(i, n));
  }

  if (sc::emis_method_soil == sc::emis_method_soil_feldman_desert)
    throw std::runtime_error("lw_rad_tile_code: emis_method_soil feldman_desert (specemis) not ported");
  if (sc::emis_method_sea == sc::emis_method_sea_feldman || sc::emis_method_sea == sc::emis_method_sea_iremis)
    throw std::runtime_error("lw_rad_tile_code: emis_method_sea feldman/iremis (specemis) not ported");

  // Now set the tile_lw_albedo for land, sea and sea-ice tiles. Spectral emissivities
  // (specemis_soil/specemis_sea) are only used for non-fixed methods, thrown above.
  for (int i = 1; i <= seg_len; ++i) {
    for (int i_band = 1; i_band <= n_band; ++i_band) {
      // Land tile albedos
      int df_rtile = n_surf_tile * (i_band - 1);
      for (int i_tile = 1; i_tile <= n_land_tile; ++i_tile) {
        df_rtile = df_rtile + 1;
        tile_lw_albedo[ml(i) + df_rtile - 2] = tile_lw_grey_albedo[mt(i) + i_tile - 2];
      }
      // Sea tile albedos
      df_rtile = first_sea_tile - 1 + n_surf_tile * (i_band - 1);
      for (int i_tile = first_sea_tile; i_tile <= first_sea_tile + n_sea_tile - 1; ++i_tile) {
        df_rtile = df_rtile + 1;
        tile_lw_albedo[ml(i) + df_rtile - 2] = tile_lw_grey_albedo[mt(i) + i_tile - 2];
      }
      // Sea-ice tile albedos
      df_rtile = first_sea_ice_tile - 1 + n_surf_tile * (i_band - 1);
      for (int i_tile = first_sea_ice_tile; i_tile <= first_sea_ice_tile + n_sea_ice_tile - 1; ++i_tile) {
        df_rtile = df_rtile + 1;
        tile_lw_albedo[ml(i) + df_rtile - 2] = tile_lw_grey_albedo[mt(i) + i_tile - 2];
      }
    }
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  jules_control_init_mod::init(ctx.config);
  nvegparm::init(ctx.config);
  pftparm::init(ctx.config);
  surface_config_mod::init_emis(ctx.config);
  l_moruses_emissivity = ctx.config.get_logical("jules_urban", "l_moruses_emissivity", false);
  const int32_t ndf_lw = r.i4s("ndf_ads1_tile_lw_albedo"), ndf_t = r.i4s("ndf_a2_te_lw_gy_ao"),
                ndf_p = r.i4s("ndf_ads3_leaf_area_index"), ndf_2 = r.i4s("ndf_ads4_soil_roughness");
  lw_rad_tile_code(r.i4s("nlayers_tile_lw_albedo"), r.i4s("ncell_2d_no_halos"), r.r8("tile_lw_albedo_data"),
                   r.r8("tile_lw_grey_albedo_data"), r.r8("tile_fraction_data"), r.r8("tile_temperature_data"),
                   r.r8("tile_snow_mass_data"), r.r8("leaf_area_index_data"), r.r8("canopy_height_data"),
                   r.r8("soil_roughness_data"), r.r8("urbztm_data"), r.r8("urbemisc_data"), r.i4s("n_lw_band"),
                   ndf_lw, r.i4s("undf_ads1_tile_lw_albedo"), r.i4("map_ads1_tile_lw_albedo"), ndf_t,
                   r.i4s("undf_a2_te_lw_gy_ao"), r.i4("map_a2_te_lw_gy_ao"), ndf_p,
                   r.i4s("undf_ads3_leaf_area_index"), r.i4("map_ads3_leaf_area_index"), ndf_2,
                   r.i4s("undf_ads4_soil_roughness"), r.i4("map_ads4_soil_roughness"));
}

}  // namespace

LFRIC_KCAP_KERNEL("lw_rad_tile", run);

}  // namespace lfric::physics
