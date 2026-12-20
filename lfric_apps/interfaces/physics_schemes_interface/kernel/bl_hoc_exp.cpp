// bl_hoc_exp_kernel_mod (lfric_atm): the explicit higher-order-closure (Mellor-Yamada) boundary layer, translated by
// hoc/f2c into physics/hoc/gen. One call over the domain.
#include <algorithm>

#include "science/physics_schemes/hoc/gen/bl_hoc_exp_kernel_mod.hpp"
#include "science/physics_schemes/hoc/hand/hoc_init.hpp"
#include "support/kcap.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cderived_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const NamelistFile& nml = ctx.config;
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  jules_surface_mod::init_fm_drag(nml);
  extrusion_config_mod::init_planet_radius(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_model_levels(nml);
  mixing_config_mod::init(nml);
  bl_option_mod::init(nml);
  hoc::init_hoc(nml);
  cv_run_mod::init(nml);
  cloud_inputs_mod::init_precip_cloud(nml);
  cloud_inputs_mod::init_cloud_area(nml);
  cloud_inputs_mod::init_bl_cloud(nml);
  mphys_inputs_mod::l_progn_tnuc = nml.get_logical("microphysics", "prog_tnuc", false);
  timestep_mod::init(nml);
  level_heights_mod::init(nml);
  const int nlayers = r.i4s("nlayers_theta"), seg_len = r.i4s("ncell_2d_no_halos");
  // um_domain_init: nl_bl_levels from the eta levels
  {
    const double domain_height = nml.get_real("extrusion", "domain_height");
    int k = 1;
    while (k < nlsizes_namelist_mod::bl_levels && domain_height * level_heights_mod::eta_theta_levels[k] < 6000.0) ++k;
    bl_option_mod::nl_bl_levels = k;
  }
  // um_domain_init: delta_lambda (as bl_exp's runner: preset by a driver that has every rank's delta)
  if (cderived_mod::delta_lambda == -1073741824.0) {
    kcap::Array& d = r.get("delta_data");
    const double* dd = d.r8();
    const std::size_t owned = std::min<std::size_t>(d.count(), std::size_t(seg_len) * std::size_t(nlayers + 1));
    double sum_delta = 0.0, sum_ones = 0.0;
    for (std::size_t i = 0; i < owned; ++i) {
      sum_delta += dd[i];
      sum_ones += 1.0;
    }
    cderived_mod::delta_lambda = sum_delta / (sum_ones * extrusion_config_mod::planet_radius);
    cderived_mod::delta_phi = cderived_mod::delta_lambda;
  }
  // um_sizes_init(ncells) before the invoke, um_sizes_init(1) after
  atm_fields_bounds_mod::set_bounds_all(seg_len, 1, nlsizes_namelist_mod::model_levels);
  using hoc::bl_hoc_exp_code;
  V1<double> v_master_length = r.get("master_length_data").count() > 1 ? V1<double>{r.r8("master_length_data"), 1, int(r.get("master_length_data").count())} : V1<double>{};
  V1<double> v_rhogamu_bl = r.get("rhogamu_bl_data").count() > 1 ? V1<double>{r.r8("rhogamu_bl_data"), 1, int(r.get("rhogamu_bl_data").count())} : V1<double>{};
  V1<double> v_rhogamv_bl = r.get("rhogamv_bl_data").count() > 1 ? V1<double>{r.r8("rhogamv_bl_data"), 1, int(r.get("rhogamv_bl_data").count())} : V1<double>{};
  V1<double> v_rhogamt_bl = r.get("rhogamt_bl_data").count() > 1 ? V1<double>{r.r8("rhogamt_bl_data"), 1, int(r.get("rhogamt_bl_data").count())} : V1<double>{};
  V1<double> v_rhogamq_bl = r.get("rhogamq_bl_data").count() > 1 ? V1<double>{r.r8("rhogamq_bl_data"), 1, int(r.get("rhogamq_bl_data").count())} : V1<double>{};
  V1<double> v_tke_shr_prod = r.get("tke_shr_prod_data").count() > 1 ? V1<double>{r.r8("tke_shr_prod_data"), 1, int(r.get("tke_shr_prod_data").count())} : V1<double>{};
  V1<double> v_tke_boy_prod = r.get("tke_boy_prod_data").count() > 1 ? V1<double>{r.r8("tke_boy_prod_data"), 1, int(r.get("tke_boy_prod_data").count())} : V1<double>{};
  V1<double> v_tke_dissp = r.get("tke_dissp_data").count() > 1 ? V1<double>{r.r8("tke_dissp_data"), 1, int(r.get("tke_dissp_data").count())} : V1<double>{};
  V1<double> v_sm25 = r.get("sm25_data").count() > 1 ? V1<double>{r.r8("sm25_data"), 1, int(r.get("sm25_data").count())} : V1<double>{};
  V1<double> v_sh25 = r.get("sh25_data").count() > 1 ? V1<double>{r.r8("sh25_data"), 1, int(r.get("sh25_data").count())} : V1<double>{};
  V1<double> v_dbdz = r.get("dbdz_data").count() > 1 ? V1<double>{r.r8("dbdz_data"), 1, int(r.get("dbdz_data").count())} : V1<double>{};
  V1<double> v_dvdzm = r.get("dvdzm_data").count() > 1 ? V1<double>{r.r8("dvdzm_data"), 1, int(r.get("dvdzm_data").count())} : V1<double>{};
  bl_hoc_exp_code(r.i4s("nlayers_theta"),
      r.i4s("ncell_2d_no_halos"),
      r.r8("theta_data"),
      r.r8("rho_data"),
      r.r8("rho_in_wth_data"),
      r.r8("wetrho_in_wth_data"),
      r.r8("exner_data"),
      r.r8("exner_in_wth_data"),
      r.r8("u_in_w3_data"),
      r.r8("v_in_w3_data"),
      r.r8("w_in_wth_data"),
      r.r8("mr_n_data"),
      r.r8("mr_n_1_data"),
      r.r8("mr_ice_data"),
      r.r8("height_w3_data"),
      r.r8("height_wth_data"),
      r.r8("dz_wth_data"),
      r.r8("rdz_w3_data"),
      r.r8("dtrdz_wth_data"),
      r.r8("shear_data"),
      r.r8("delta_data"),
      r.r8("zh_data"),
      r.i4("ntml_data"),
      r.i4("cumulus_data"),
      r.r8("tile_fraction_data"),
      r.r8("sd_orog_data"),
      r.r8("peak_to_trough_orog_data"),
      r.r8("silhouette_area_orog_data"),
      r.r8("tile_temperature_data"),
      r.r8("cf_bulk_data"),
      r.r8("cf_liquid_data"),
      r.r8("tnuc_data"),
      r.r8("tnuc_nlcl_data"),
      r.r8("visc_m_data"),
      r.r8("visc_h_data"),
      r.r8("dw_bl_data"),
      r.r8("rhokm_bl_data"),
      r.r8("surf_interp_data"),
      r.r8("rhokh_bl_data"),
      r.r8("tke_bl_data"),
      r.r8("tsq_bl_data"),
      r.r8("qsq_bl_data"),
      r.r8("cov_bl_data"),
      r.r8("zhpar_shcu_data"),
      r.r8("rhogamu_w3_data"),
      r.r8("rhogamv_w3_data"),
      r.r8("leonard_klm_tke_data"),
      r.r8("leonard_klh_tke_data"),
      r.r8("bq_bl_data"),
      r.r8("bt_bl_data"),
      r.r8("moist_flux_bl_data"),
      r.r8("heat_flux_bl_data"),
      r.r8("dtrdz_tq_bl_data"),
      r.r8("fd_taux_data"),
      r.r8("fd_tauy_data"),
      r.r8("sea_u_current_ptr_data"),
      r.r8("sea_v_current_ptr_data"),
      v_master_length,
      r.r8("gradrinr_data"),
      v_rhogamu_bl,
      v_rhogamv_bl,
      v_rhogamt_bl,
      v_rhogamq_bl,
      v_tke_shr_prod,
      v_tke_boy_prod,
      v_tke_dissp,
      v_sm25,
      v_sh25,
      v_dbdz,
      v_dvdzm,
      r.r8("z0m_eff_data"),
      r.r8("ustar_data"),
      r.r8("z_lcl_data"),
      r.r8("inv_depth_data"),
      r.r8("qcl_at_inv_top_data"),
      r.i4("shallow_flag_data"),
      r.r8("uw0_flux_data"),
      r.r8("vw0_flux_data"),
      r.r8("lcl_height_data"),
      r.r8("parcel_top_data"),
      r.i4("level_parcel_top_data"),
      r.r8("wstar_data"),
      r.r8("thv_flux_data"),
      r.r8("parcel_buoyancy_data"),
      r.r8("qsat_at_lcl_data"),
      r.i4("bl_type_ind_data"),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_w3"),
      r.i4s("undf_w3"),
      r.i4("map_w3"),
      r.i4s("ndf_ads1_zh"),
      r.i4s("undf_ads1_zh"),
      r.i4("map_ads1_zh"),
      r.i4s("ndf_ads2_tile_fraction"),
      r.i4s("undf_ads2_tile_fraction"),
      r.i4("map_ads2_tile_fraction"),
      r.i4s("ndf_ads3_surf_interp"),
      r.i4s("undf_ads3_surf_interp"),
      r.i4("map_ads3_surf_interp"),
      r.i4s("ndf_ads4_bl_type_ind"),
      r.i4s("undf_ads4_bl_type_ind"),
      r.i4("map_ads4_bl_type_ind"));
  atm_fields_bounds_mod::set_bounds_all(1, 1, nlsizes_namelist_mod::model_levels);
}

}  // namespace

LFRIC_KCAP_KERNEL("bl_hoc_exp", run);

}  // namespace lfric::physics
