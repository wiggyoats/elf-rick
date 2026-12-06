// lw_rad_tile_kernel_mod: LW surface tile albedos (grey and per band).
#include "physics/kernels/lw_rad_tile.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <vector>

#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/sparm_jls.hpp"
#include "physics/jules/tilepts_jls.hpp"
#include "physics/kcap.hpp"
#include "physics/um/modules/surface_config_mod.hpp"

namespace lfric::physics {

namespace {
bool l_moruses_emissivity = false;  // jules_urban_config default
bool l_urban2t_cfg = false;
}

void lw_rad_tile_code(int32_t /*nlayers*/, int32_t seg_len, double* tile_lw_albedo, double* tile_lw_grey_albedo,
                      const double* tile_fraction, const double* /*tile_temperature*/, const double* tile_snow_mass,
                      const double* leaf_area_index, const double* canopy_height,
                      const double* soil_roughness, const double* urbztm, const double* urbemisc,
                      int32_t n_band, int32_t ndf_lw_tile, int32_t /*undf_lw_tile*/, const int32_t* map_lw_tile,
                      int32_t ndf_tile, int32_t /*undf_tile*/, const int32_t* map_tile, int32_t ndf_pft,
                      int32_t /*undf_pft*/, const int32_t* map_pft, int32_t ndf_2d, int32_t /*undf_2d*/,
                      const int32_t* map_2d) {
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
  auto mp = [&](int i) { return map_pft[std::size_t(i - 1) * ndf_pft]; };  // map_pft(1,i)
  auto m2 = [&](int i) { return map_2d[std::size_t(i - 1) * ndf_2d]; };  // map_2d(1,i)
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
  if (update_required) {
    // snow on land tiles: sparm gives the tile roughness, from which the snow cover fraction follows
    int land_field = 0;
    std::vector<double> flandg(seg_len);
    for (int i = 1; i <= seg_len; ++i) {
      flandg[i - 1] = 0.0;
      for (int n = 1; n <= n_land_tile; ++n) flandg[i - 1] = flandg[i - 1] + tile_fraction[mt(i) + n - 2];
      if (flandg[i - 1] > 0.0) land_field = land_field + 1;
    }
    const int ntype = st::ntype;
    A2<double> frac_surft(1, land_field, 1, n_land_tile), snow_surft(1, land_field, 1, n_land_tile);
    A2<double> lai_pft(1, land_field, 1, npft), canht_pft(1, land_field, 1, npft);
    A2<double> catch_snow_surft(1, land_field, 1, n_land_tile), catch_surft(1, land_field, 1, n_land_tile),
        z0_surft(1, land_field, 1, n_land_tile), z0h_bare_surft(1, land_field, 1, n_land_tile);
    A1<double> z0m_soil_gb(1, land_field), ztm_gb(1, land_field);
    A1<int> surft_pts(1, ntype), land_index(1, land_field);
    A2<int> surft_index(1, land_field, 1, ntype);
    std::unique_ptr<bool[]> l_lice_point(new bool[land_field]()), l_lice_surft(new bool[ntype]());
    int l = 0;
    for (int i = 1; i <= seg_len; ++i)
      if (flandg[i - 1] > 0.0) {
        l = l + 1;
        land_index(l) = i;
      }
    for (l = 1; l <= land_field; ++l) {
      const int i = land_index(l);
      for (int n = 1; n <= n_land_tile; ++n) frac_surft(l, n) = tile_fraction[mt(i) + n - 2] / flandg[i - 1];
    }
    // ainfo%l_lice_point is .false. here (ancil_info_alloc)
    tilepts(land_field, frac_surft, surft_pts, surft_index, V1<bool>{l_lice_point.get(), 1},
            V1<bool>{l_lice_surft.get(), 1});
    for (l = 1; l <= land_field; ++l) {
      const int i = land_index(l);
      for (int n = 1; n <= n_land_tile; ++n) snow_surft(l, n) = tile_snow_mass[mt(i) + n - 2];
      for (int n = 1; n <= npft; ++n) {
        lai_pft(l, n) = leaf_area_index[mp(i) + n - 2];
        canht_pft(l, n) = canopy_height[mp(i) + n - 2];
      }
      z0m_soil_gb(l) = soil_roughness[m2(i) - 1];
    }
    if (l_urban2t_cfg)
      for (l = 1; l <= land_field; ++l) ztm_gb(l) = urbztm[m2(land_index(l)) - 1];
    sparm(land_field, n_land_tile, surft_pts, surft_index, frac_surft, canht_pft, lai_pft, z0m_soil_gb,
          catch_snow_surft, catch_surft, z0_surft, z0h_bare_surft, ztm_gb);
    for (int n = 1; n <= n_land_tile; ++n)
      for (int k = 1; k <= surft_pts(n); ++k) {
        l = surft_index(k, n);
        const int i = land_index(l);
        SF(i, n) = (std::max(0.0, snow_surft(l, n)) /
                    (std::max(0.0, snow_surft(l, n)) + (10.0 * z0_surft(l, n)) * jules_snow_mod::rho_snow_const));
      }
  }

  // Recompute grey albedos for land tiles (snow could have melted)
  for (int n = 1; n <= npft; ++n)
    for (int i = 1; i <= seg_len; ++i)
      tile_lw_grey_albedo[mt(i) + n - 2] =
          1.0 - (emis_pft[n - 1] + (emis_nvg[ice - npft - 1] - emis_pft[n - 1]) * SF(i, n));
  for (int n = npft + 1; n <= n_land_tile; ++n) {
    if (l_moruses_emissivity && n == st::urban_canyon) {
      for (int i = 1; i <= seg_len; ++i) tile_lw_grey_albedo[mt(i) + n - 2] = 1.0 - urbemisc[m2(i) - 1];
      continue;
    }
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
  // Two call sites: the radiation-timestep one (lw spectrum) and the increment one (lwinc spectrum, with its own
  // argument names in the record).
  const bool inc = !r.has("ndf_ads1_tile_lw_albedo");
  const std::string sfx = inc ? "inc" : "";
  const std::string a_lw = "tile_lw" + sfx + "_albedo";
  l_urban2t_cfg = ctx.config.get_logical("jules_surface", "l_urban2t", false);
  jules_surface_types_mod::init(ctx.config);
  jules_surface_types_mod::init_albedo(ctx.config);
  jules_vegetation_mod::init(ctx.config);
  jules_snow_mod::init_canopy_snow(ctx.config);
  jules_surface_mod::init_tiles(ctx.config);
  const int32_t ndf_lw = r.i4s(inc ? "ndf_a1_te_lc_ao" : "ndf_ads1_tile_lw_albedo"),
                ndf_t = r.i4s("ndf_a2_te_lw_gy_ao"),
                ndf_p = r.i4s("ndf_ads3_leaf_area_index"), ndf_2 = r.i4s("ndf_ads4_soil_roughness");
  lw_rad_tile_code(r.i4s("nlayers_" + a_lw), r.i4s("ncell_2d_no_halos"), r.r8(a_lw + "_data"),
                   r.r8("tile_lw_grey_albedo_data"), r.r8("tile_fraction_data"), r.r8("tile_temperature_data"),
                   r.r8("tile_snow_mass_data"), r.r8("leaf_area_index_data"), r.r8("canopy_height_data"),
                   r.r8("soil_roughness_data"), r.r8("urbztm_data"), r.r8("urbemisc_data"),
                   r.i4s(inc ? "n_lwinc_band" : "n_lw_band"), ndf_lw,
                   r.i4s(inc ? "undf_a1_te_lc_ao" : "undf_ads1_tile_lw_albedo"),
                   r.i4(inc ? "map_a1_te_lc_ao" : "map_ads1_tile_lw_albedo"), ndf_t,
                   r.i4s("undf_a2_te_lw_gy_ao"), r.i4("map_a2_te_lw_gy_ao"), ndf_p,
                   r.i4s("undf_ads3_leaf_area_index"), r.i4("map_ads3_leaf_area_index"), ndf_2,
                   r.i4s("undf_ads4_soil_roughness"), r.i4("map_ads4_soil_roughness"));
}

}  // namespace

LFRIC_KCAP_KERNEL("lw_rad_tile", run);

}  // namespace lfric::physics
