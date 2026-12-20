// initial_surface_kernel_mod: set tile fractions/temperatures, LAI, canopy height and LW grey albedo.
#include "interfaces/jules_interface/kernel/initial_surface.hpp"

#include "interfaces/jules_interface/modules/ideal_surface_config_mod.hpp"
#include "interfaces/jules_interface/modules/jules_control_init_mod.hpp"
#include "jules/modules/jules_sea_seaice_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/nvegparm_mod.hpp"
#include "jules/modules/pftparm_mod.hpp"
#include "support/kcap.hpp"

namespace lfric::physics {

void initial_surface_code(int32_t /*nlayers*/, double* tile_fraction, double* leaf_area_index, double* canopy_height,
                          double* tile_temperature, double* tile_lw_grey_albedo, int32_t /*ndf_tile*/,
                          int32_t /*undf_tile*/, const int32_t* map_tile, int32_t /*ndf_pft*/, int32_t /*undf_pft*/,
                          const int32_t* map_pft, bool surface_jules) {
  namespace cfg = ideal_surface_config_mod;
  using namespace jules_control_init_mod;
  const int npft = jules_surface_types_mod::npft;

  for (int i = 1; i <= n_surf_tile; ++i) {
    tile_fraction[map_tile[0] + i - 2] = cfg::surf_tile_fracs[i - 1];
    tile_temperature[map_tile[0] + i - 2] = cfg::surf_tile_temps[i - 1];
  }

  if (!surface_jules) return;  // surface /= surface_jules: the rest is skipped

  for (int i = 1; i <= npft; ++i) {
    leaf_area_index[map_pft[0] + i - 2] = cfg::leaf_area_index[i - 1];
    canopy_height[map_pft[0] + i - 2] = cfg::canopy_height[i - 1];
  }

  for (int i = 1; i <= n_land_tile; ++i) {
    if (i <= npft)
      tile_lw_grey_albedo[map_tile[0] + i - 2] = 1.0 - pftparm::emis_pft[i - 1];
    else
      tile_lw_grey_albedo[map_tile[0] + i - 2] = 1.0 - nvegparm::emis_nvg[i - npft - 1];
  }

  for (int i = first_sea_tile; i <= first_sea_tile + n_sea_tile - 1; ++i)
    tile_lw_grey_albedo[map_tile[0] + i - 2] = 1.0 - jules_sea_seaice_mod::emis_sea;

  for (int i = first_sea_ice_tile; i <= first_sea_ice_tile + n_sea_ice_tile - 1; ++i)
    tile_lw_grey_albedo[map_tile[0] + i - 2] = 1.0 - jules_sea_seaice_mod::emis_sice;
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const std::string surface = ctx.config.get_string("section_choice", "surface");
  if (surface != "jules" && surface != "none")
    throw std::runtime_error("initial_surface: surface scheme " + surface + " not ported");
  const bool surface_jules = surface == "jules";
  ideal_surface_config_mod::init(ctx.config);
  jules_control_init_mod::init(ctx.config);
  if (surface_jules) {
    nvegparm::init(ctx.config);
    pftparm::init(ctx.config);
  }
  const int32_t ndf_tile = r.i4s("ndf_ads1_tile_fraction"), ndf_pft = r.i4s("ndf_ads2_leaf_area_index");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    initial_surface_code(r.i4s("nlayers_tile_fraction"), r.r8("tile_fraction_data"), r.r8("leaf_area_index_data"),
                         r.r8("canopy_height_data"), r.r8("tile_temperature_data"),
                         r.r8("tile_lw_grey_albedo_data"), ndf_tile, r.i4s("undf_ads1_tile_fraction"),
                         r.i4("map_ads1_tile_fraction") + std::size_t(cell - 1) * ndf_tile, ndf_pft,
                         r.i4s("undf_ads2_leaf_area_index"),
                         r.i4("map_ads2_leaf_area_index") + std::size_t(cell - 1) * ndf_pft, surface_jules);
}

}  // namespace

LFRIC_KCAP_KERNEL("initial_surface", run);

}  // namespace lfric::physics
