// initial_snow_kernel_mod: set the snow state from the ideal_surface namelist.
#include "interfaces/jules_interface/kernel/initial_snow.hpp"

#include "interfaces/jules_interface/modules/ideal_surface_config_mod.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {

void initial_snow_code(int32_t /*nlayers*/, double* tile_snow_mass, int32_t* n_snow_layers, double* snow_depth,
                       double* snow_layer_thickness, double* snow_layer_ice_mass, double* snow_layer_temp,
                       int32_t /*ndf_tile*/, int32_t /*undf_tile*/, const int32_t* map_tile, int32_t /*ndf_snow*/,
                       int32_t /*undf_snow*/, const int32_t* map_snow) {
  namespace cfg = ideal_surface_config_mod;
  const int n_surf_tile = jules_control_init_mod::n_surf_tile;
  const int n_land_tile = jules_control_init_mod::n_land_tile;
  const int nsmax = jules_snow_mod::nsmax;

  for (int i = 1; i <= n_surf_tile; ++i) {
    tile_snow_mass[map_tile[0] + i - 2] = cfg::tile_snow_mass[i - 1];
    n_snow_layers[map_tile[0] + i - 2] = int32_t(cfg::n_snow_layers[i - 1]);
    snow_depth[map_tile[0] + i - 2] = cfg::snow_depth[i - 1];
  }

  int i_snow = 0;
  for (int i = 1; i <= n_land_tile; ++i)
    for (int j = 1; j <= nsmax; ++j) {
      i_snow = i_snow + 1;
      const int idx = i + (j - 1) * n_land_tile;
      snow_layer_thickness[map_snow[0] + i_snow - 2] = cfg::snow_layer_thickness[idx - 1];
      snow_layer_ice_mass[map_snow[0] + i_snow - 2] = cfg::snow_layer_ice_mass[idx - 1];
      snow_layer_temp[map_snow[0] + i_snow - 2] = cfg::snow_layer_temp[idx - 1];
    }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  ideal_surface_config_mod::init(ctx.config);
  jules_control_init_mod::init(ctx.config);
  const int32_t ndf_tile = r.i4s("ndf_ads1_tile_snow_mass"), ndf_snow = r.i4s("ndf_a2_sw_lr_ts");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    initial_snow_code(r.i4s("nlayers_tile_snow_mass"), r.r8("tile_snow_mass_data"), r.i4("n_snow_layers_data"),
                      r.r8("snow_depth_data"), r.r8("snow_layer_thickness_data"), r.r8("snow_layer_ice_mass_data"),
                      r.r8("snow_layer_temp_data"), ndf_tile, r.i4s("undf_ads1_tile_snow_mass"),
                      r.i4("map_ads1_tile_snow_mass") + std::size_t(cell - 1) * ndf_tile, ndf_snow,
                      r.i4s("undf_a2_sw_lr_ts"), r.i4("map_a2_sw_lr_ts") + std::size_t(cell - 1) * ndf_snow);
}

}  // namespace

LFRIC_KCAP_KERNEL("initial_snow", run);

}  // namespace lfric::physics
