// jules_extra_kernel_mod (lfric_atm): the JULES "extra" scheme (soil hydrology, snow, runoff, vegetation
// parameters), ported for a domain with no land points (the BOMEX case: sea fraction 1). The Fortran sums the
// land tile fractions, and when there is no land point it returns before touching anything; any land point
// throws (the land code is not ported).
#include "physics/kernels/jules_extra.hpp"

#include <algorithm>
#include <stdexcept>

#include "physics/jules/modules/jules_control_init_mod.hpp"
#include "physics/kcap.hpp"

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
  int land_pts = 0;
  for (int i = 1; i <= seg_len; ++i) {
    // flandg(i,1) = min(sum of the tile fractions of the nsurft tiles, 1)
    double flandg = 0.0;
    for (int n = 1; n <= nsurft; ++n) flandg = flandg + tile_fraction[map_tile[(i - 1) * ndf_tile] + n - 1 - 1];
    flandg = std::min(flandg, 1.0);
    if (flandg > 0.0) land_pts = land_pts + 1;
  }
  if (land_pts == 0) return;
  throw std::runtime_error("jules_extra: land points not ported");
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  jules_control_init_mod::init(ctx.config);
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
      r.r8("soil_moisture_content_data"),
      r.r8("grid_snow_mass_data"),
      r.r8("throughfall_data"),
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
