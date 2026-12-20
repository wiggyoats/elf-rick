// smith_kernel_mod (lfric_atm): the Smith large-scale cloud scheme (ls_arcld), translated by hoc/f2c into
// physics/hoc/gen. One call over the domain.
#include "science/physics_schemes/hoc/gen/smith_kernel_mod.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const auto& c = ctx.config;
  planet_constants_mod::init(c);
  mphys_inputs_mod::init(c);
  cloud_inputs_mod::init_precip_cloud(c);
  cloud_inputs_mod::init_cloud_area(c);
  nlsizes_namelist_mod::init_bl_levels(c);
  nlsizes_namelist_mod::init_model_levels(c);
  gen_phys_inputs_mod::l_mr_physics = true;
  using hoc::smith_code;
  // um_sizes_init(ncells) before the invoke, um_sizes_init(1) after
  atm_fields_bounds_mod::set_bounds_all(r.i4s("ncell_2d_no_halos"), 1, nlsizes_namelist_mod::model_levels);

  smith_code(r.i4s("nlayers_theta"),
      r.i4s("ncell_2d_no_halos"),
      r.r8("theta_data"),
      r.r8("exner_data"),
      r.r8("exner_wth_data"),
      r.r8("rh_crit_data"),
      r.i4("ntml_data"),
      r.i4("cumulus_data"),
      r.r8("mr_data"),
      r.r8("mr_1_data"),
      r.r8("mr_ice_data"),
      r.r8("cf_area_data"),
      r.r8("cf_fro_data"),
      r.r8("cf_liq_data"),
      r.r8("cf_bulk_data"),
      r.r8("theta_inc_data"),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_w3"),
      r.i4s("undf_w3"),
      r.i4("map_w3"),
      r.i4s("ndf_ads1_ntml"),
      r.i4s("undf_ads1_ntml"),
      r.i4("map_ads1_ntml"));
  atm_fields_bounds_mod::set_bounds_all(1, 1, nlsizes_namelist_mod::model_levels);
}

}  // namespace

LFRIC_KCAP_KERNEL("smith", run);

}  // namespace lfric::physics
