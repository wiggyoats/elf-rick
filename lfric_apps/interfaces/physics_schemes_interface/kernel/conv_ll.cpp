// conv_ll (Lambert-Lewis convection) — kcap runner for the f2c-translated kernel.
#include "science/physics_schemes/um/conv_ll_kernel_mod.hpp"

#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics {

namespace {

void init_conv_ll(const lfric::NamelistFile& nml) {
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  cv_run_mod::init_llcs(nml);  // llcs_* options + i_convection_vn
  timestep_mod::init(nml);     // timestep (used by time_relax / rain)
  nlsizes_namelist_mod::init_model_levels(nml);  // model_levels = nlayers (llcs_control reads it)
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  init_conv_ll(ctx.config);
  conv_ll_code(r.i4s("nlayers_dt_conv"),
               r.r8("dt_conv_data"), r.r8("dmv_conv_data"), r.r8("dmcl_conv_data"), r.r8("dcfl_conv_data"),
               r.r8("theta_latest_data"), r.r8("mr_data"), r.r8("mr_1_data"),
               r.r8("exner_in_wth_data"), r.r8("exner_data"), r.r8("conv_rain_data"),
               r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"),
               r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3"),
               r.i4s("ndf_ads1_conv_rain"), r.i4s("undf_ads1_conv_rain"), r.i4("map_ads1_conv_rain"));
}

}  // namespace

LFRIC_KCAP_KERNEL("conv_ll", run);

}  // namespace lfric::physics
