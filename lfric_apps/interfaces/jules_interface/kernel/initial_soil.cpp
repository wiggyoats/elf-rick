// initial_soil_kernel_mod: set the soil temperature and moisture profiles from the ideal_surface namelist.
#include "interfaces/jules_interface/kernel/initial_soil.hpp"

#include "interfaces/jules_interface/modules/ideal_surface_config_mod.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace lfric::physics {

void initial_soil_code(int32_t /*nlayers*/, double* soil_temperature, double* soil_moisture, int32_t /*ndf_soil*/,
                       int32_t /*undf_soil*/, const int32_t* map_soil) {
  const int sm_levels = nlsizes_namelist_mod::sm_levels;
  for (int k = 1; k <= sm_levels; ++k) {
    soil_temperature[map_soil[0] + k - 2] = ideal_surface_config_mod::soil_temperature[k - 1];
    soil_moisture[map_soil[0] + k - 2] = ideal_surface_config_mod::soil_moisture[k - 1];
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  ideal_surface_config_mod::init(ctx.config);
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    initial_soil_code(r.i4s("nlayers_soil_temperature"), r.r8("soil_temperature_data"), r.r8("soil_moisture_data"),
                      r.i4s("ndf_a1_sl_te"), r.i4s("undf_a1_sl_te"),
                      r.i4("map_a1_sl_te") + std::size_t(cell - 1) * r.i4s("ndf_a1_sl_te"));
}

}  // namespace

LFRIC_KCAP_KERNEL("initial_soil", run);

}  // namespace lfric::physics
