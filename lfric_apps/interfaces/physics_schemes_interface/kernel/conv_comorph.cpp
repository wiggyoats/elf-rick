#define _GNU_SOURCE 1
// conv_comorph_kernel_mod (CoMorph convection): kcap runner for the f2c-generated port in
// physics/comorph/gen. Config init mirrors um_physics_init_mod (comorph branch).
#include "interfaces/physics_schemes_interface/kernel/conv_comorph.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/comorph/gen/conv_comorph_kernel_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_um_namelist_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/cv_dependent_switch_mod.hpp"
#include "science/physics_schemes/um/modules/jules_control_init_mod.hpp"
#include "science/physics_schemes/um/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/modules/mixing_config_mod.hpp"
#include "science/physics_schemes/um/modules/timestepping_config_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"

#include <cfenv>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace lfric::physics {

namespace {

using namespace lfric::physics::cm;
namespace cn = lfric::physics::cm::comorph_um_namelist_mod;

V1<double> vopt(kcap::Record& r, const std::string& n) {
  kcap::Array& a = r.get(n);
  V1<double> v;
  if (a.count() > 1) { v.p = a.r8(); v.lo = 1; v.n = int(a.count()); }
  return v;
}

void init_conv_comorph(const lfric::NamelistFile& nml, int ncells, int nlayers) {
  planet_constants_mod::init(nml);
  planet_constants_mod::init_radius(nml);
  jules_control_init_mod::init(nml);
  jules_surface_mod::init_srf_ex_cnv_gust(nml);
  mixing_config_mod::init(nml);
  timestepping_config_mod::init(nml);
  microphysics_config_mod::init(nml);
  mphys_inputs_mod::init(nml);
  mphys_inputs_mod::init_precip(nml);
  bl_option_mod::init(nml);
  timestep_mod::init(nml);
  nlsizes_namelist_mod::init_bl_levels(nml);
  nlsizes_namelist_mod::init_n_cca_lev(nml);
  nlsizes_namelist_mod::model_levels = nlayers;
  nlsizes_namelist_mod::row_length = ncells;
  nlsizes_namelist_mod::rows = 1;
  atm_fields_bounds_mod::set_bounds_all(ncells, 1, nlayers);

  // Options which differ for comorph (um_physics_init_mod 1055-1156)
  cv_run_mod::i_convection_vn = 2;  // i_cv_comorph
  cv_run_mod::l_mom = true;
  cv_run_mod::l_ccrad = true;
  cv_run_mod::l_conv_prog_dtheta = nml.get_logical("convection", "l_conv_prog_dtheta");
  cv_run_mod::l_conv_prog_dq = nml.get_logical("convection", "l_conv_prog_dq");
  cv_run_mod::tau_conv_prog_dtheta = 2700.0;
  cv_run_mod::tau_conv_prog_dq = 2700.0;
  auto R = [&](const char* k) { return nml.get_real("comorph", k); };
  cn::n_dndraft_types = nml.get_int("comorph", "n_dndraft_types");
  cn::cf_conv_fac = R("cf_conv_fac");
  cn::wind_w_buoy_fac = R("wind_w_buoy_fac");
  cn::overlap_power = R("overlap_power");
  cn::rain_area_min = R("rain_area_min");
  cn::par_gen_mass_fac = R("par_gen_mass_fac");
  cn::par_gen_pert_fac = R("par_gen_pert_fac");
  cn::par_gen_core_fac = R("par_gen_core_fac");
  cn::par_gen_rhpert = R("par_gen_rhpert");
  const std::string pri = nml.get_string("comorph", "par_radius_init_method");
  if (pri == "constant") cn::par_radius_init_method = 0;
  else if (pri == "linear_p") cn::par_radius_init_method = cn::rain_dependence;
  else if (pri == "linear_prq") cn::par_radius_init_method = cn::qfacrain_dependence;
  else if (pri == "linear_prq_w") cn::par_radius_init_method = cn::w_dependence;
  else if (pri == "linear_p_q") cn::par_radius_init_method = cn::linear_qfacrain_dep;
  cn::par_radius_knob = R("par_radius_knob");
  cn::par_radius_knob_max = R("par_radius_knob_max");
  cn::par_radius_ppn_max = R("par_radius_ppn_max");
  cn::l_resdep_precipramp = nml.get_logical("comorph", "resdep_precipramp");
  if (nml.raw("comorph", "dx_ref")) cn::dx_ref = R("dx_ref");
  cn::ass_min_radius = R("ass_min_radius");
  cn::min_radius_fac = R("min_radius_fac");
  cn::turb_len_fac = R("turb_len_fac");
  cn::ent_coef = R("ent_coef");
  cn::l_core_ent_cmr = nml.get_logical("comorph", "core_ent_cmr");
  cn::core_ent_fac = R("core_ent_fac");
  cn::min_cmr = R("min_cmr");
  cn::max_cmr = R("max_cmr");
  cn::drag_coef_par = R("drag_coef_par");
  const std::string pre = nml.get_string("comorph", "par_radius_evol_method");
  if (pre == "constant") cn::par_radius_evol_method = comorph_constants_mod::par_radius_evol_const;
  else if (pre == "volume") cn::par_radius_evol_method = comorph_constants_mod::par_radius_evol_volume;
  else if (pre == "no_decrease") cn::par_radius_evol_method = comorph_constants_mod::par_radius_evol_no_decrease;
  else if (pre == "no_detrain") cn::par_radius_evol_method = comorph_constants_mod::par_radius_evol_no_detrain;
  const std::string ao = nml.get_string("comorph", "autoc_opt");
  if (ao == "linear") cn::autoc_opt = comorph_constants_mod::autoc_linear;
  else if (ao == "quadratic") cn::autoc_opt = comorph_constants_mod::autoc_quadratic;
  cn::coef_auto = R("coef_auto");
  cn::hetnuc_temp = R("hetnuc_temp");
  cn::cf_area_coef = R("cf_area_coef");
  cn::wind_w_fac = R("wind_w_fac");
  cn::col_eff_coef = R("col_eff_coef");
  cn::drag_coef_cond = R("drag_coef_cond");
  cn::vent_factor = R("vent_factor");
  cn::rho_rim = R("rho_rim");
  cn::nconc_cl = R("nconc_cl");
  cn::nconc_rain = R("nconc_rain");
  cn::nconc_cf = R("nconc_cf");
  cn::nconc_snow = R("nconc_snow");
  cn::nconc_graup = R("nconc_graup");
  cn::tdep_n_cl = R("tdep_n_cl");
  cn::tdep_n_cf = R("tdep_n_cf");

  // Cloud options (scheme pc2 only)
  const std::string cld = nml.get_string("cloud", "scheme");
  if (cld != "pc2") throw std::runtime_error("conv_comorph: cloud scheme /= pc2 not ported");
  cloud_inputs_mod::allicetdegc = -20.0;
  cloud_inputs_mod::starticetkelvin = 263.15;
  cloud_inputs_mod::i_cld_vn = cloud_inputs_mod::i_cld_pc2;
  cloud_inputs_mod::i_pc2_conv_coupling = 3;
  cloud_inputs_mod::l_pc2_homog_conv_pressure = true;
  cloud_inputs_mod::l_cloud_call_b4_conv = nml.get_logical("cloud", "cloud_call_b4_conv", false);
  cloud_inputs_mod::l_ensure_max_in_cloud_pc2 = nml.get_logical("cloud", "l_ensure_max_in_cloud_pc2", false);
}

void run(kcap::Record& r, const kcap::Context& ctx) {
  if (getenv("CM_FPE")) feenableexcept(FE_INVALID);
  init_conv_comorph(ctx.config, r.i4s("ncell_2d_no_halos"), r.i4s("nlayers_rho"));
  V1<double> lowest_cv_base = vopt(r, "lowest_cv_base_data");
  V1<double> lowest_cv_top = vopt(r, "lowest_cv_top_data");
  V1<double> cv_base = vopt(r, "cv_base_data");
  V1<double> cv_top = vopt(r, "cv_top_data");
  V1<double> pres_cv_base = vopt(r, "pres_cv_base_data");
  V1<double> pres_cv_top = vopt(r, "pres_cv_top_data");
  V1<double> pres_lowest_cv_base = vopt(r, "pres_lowest_cv_base_data");
  V1<double> pres_lowest_cv_top = vopt(r, "pres_lowest_cv_top_data");
  V1<double> lowest_cca_2d = vopt(r, "lowest_cca_2d_data");
  V1<double> entrain_up = vopt(r, "entrain_up_data");
  V1<double> entrain_down = vopt(r, "entrain_down_data");
  V1<double> detrain_up = vopt(r, "detrain_up_data");
  V1<double> detrain_down = vopt(r, "detrain_down_data");
  V1<double> massflux_up_half = vopt(r, "massflux_up_half_data");
  cm::conv_comorph_code(
      r.i4s("nlayers_rho"),
      r.i4s("ncell_2d_no_halos"),
      r.i4s("outer"),
      r.r8("rho_data"),
      r.r8("rho_in_wth_data"),
      r.r8("wetrho_in_w3_data"),
      r.r8("wetrho_in_wth_data"),
      r.r8("exner_data"),
      r.r8("exner_in_wth_data"),
      r.r8("delta_data"),
      r.r8("theta_data"),
      r.r8("u_in_w3_data"),
      r.r8("v_in_w3_data"),
      r.r8("w_in_wth_data"),
      r.r8("theta_latest_data"),
      r.r8("u_in_w3_latest_data"),
      r.r8("v_in_w3_latest_data"),
      r.r8("height_w3_data"),
      r.r8("height_wth_data"),
      r.r8("dt_conv_data"),
      r.r8("dmv_conv_data"),
      r.r8("dmcl_conv_data"),
      r.r8("dms_conv_data"),
      r.r8("du_conv_data"),
      r.r8("dv_conv_data"),
      r.r8("conv_prog_dtheta_data"),
      r.r8("conv_prog_dmv_data"),
      r.r8("mr_n_data"),
      r.r8("mr_n_1_data"),
      r.r8("mr_n_2_data"),
      r.r8("mr_n_3_data"),
      r.r8("mr_n_4_data"),
      r.r8("mr_n_5_data"),
      r.r8("mr_data"),
      r.r8("mr_1_data"),
      r.r8("mr_2_data"),
      r.r8("mr_3_data"),
      r.r8("mr_4_data"),
      r.r8("mr_5_data"),
      r.r8("cf_fro_data"),
      r.r8("cf_liq_data"),
      r.r8("cf_bulk_data"),
      r.r8("cca_data"),
      r.r8("ccw_data"),
      r.r8("precfrac_data"),
      r.r8("cf_liq_n_data"),
      r.r8("cf_fro_n_data"),
      r.r8("cf_bulk_n_data"),
      r.r8("cape_diluted_data"),
      r.r8("cca_2d_data"),
      r.r8("dd_mf_cb_data"),
      r.r8("massflux_up_data"),
      r.r8("massflux_down_data"),
      r.r8("tke_bl_data"),
      r.r8("pressure_inc_env_data"),
      r.r8("zh_data"),
      r.r8("zh_nonloc_data"),
      r.r8("inv_depth_data"),
      r.r8("zhsc_data"),
      r.i4("bl_type_ind_data"),
      r.r8("wvar_data"),
      r.r8("rhokm_bl_data"),
      r.r8("moist_flux_data"),
      r.r8("heat_flux_data"),
      r.r8("taux_data"),
      r.r8("tauy_data"),
      r.r8("surf_interp_data"),
      r.r8("ustar_data"),
      r.r8("ls_rain_data"),
      r.r8("ls_snow_data"),
      r.r8("conv_ppn_frac_data"),
      r.r8("dcfl_conv_data"),
      r.r8("dcff_conv_data"),
      r.r8("dbcf_conv_data"),
      r.r8("o3p_data"),
      r.r8("o1d_data"),
      r.r8("o3_data"),
      r.r8("n_data"),
      r.r8("no_data"),
      r.r8("no3_data"),
      r.r8("lumped_n_data"),
      r.r8("n2o5_data"),
      r.r8("ho2no2_data"),
      r.r8("hono2_data"),
      r.r8("h2o2_data"),
      r.r8("ch4_data"),
      r.r8("co_data"),
      r.r8("hcho_data"),
      r.r8("meoo_data"),
      r.r8("meooh_data"),
      r.r8("h_data"),
      r.r8("oh_data"),
      r.r8("ho2_data"),
      r.r8("cl_data"),
      r.r8("cl2o2_data"),
      r.r8("clo_data"),
      r.r8("oclo_data"),
      r.r8("br_data"),
      r.r8("lumped_br_data"),
      r.r8("brcl_data"),
      r.r8("brono2_data"),
      r.r8("n2o_data"),
      r.r8("lumped_cl_data"),
      r.r8("hocl_data"),
      r.r8("hbr_data"),
      r.r8("hobr_data"),
      r.r8("clono2_data"),
      r.r8("cfcl3_data"),
      r.r8("cf2cl2_data"),
      r.r8("mebr_data"),
      r.r8("hono_data"),
      r.r8("c2h6_data"),
      r.r8("etoo_data"),
      r.r8("etooh_data"),
      r.r8("mecho_data"),
      r.r8("meco3_data"),
      r.r8("pan_data"),
      r.r8("c3h8_data"),
      r.r8("n_proo_data"),
      r.r8("i_proo_data"),
      r.r8("n_prooh_data"),
      r.r8("i_prooh_data"),
      r.r8("etcho_data"),
      r.r8("etco3_data"),
      r.r8("me2co_data"),
      r.r8("mecoch2oo_data"),
      r.r8("mecoch2ooh_data"),
      r.r8("ppan_data"),
      r.r8("meono2_data"),
      r.r8("c5h8_data"),
      r.r8("iso2_data"),
      r.r8("isooh_data"),
      r.r8("ison_data"),
      r.r8("macr_data"),
      r.r8("macro2_data"),
      r.r8("macrooh_data"),
      r.r8("mpan_data"),
      r.r8("hacet_data"),
      r.r8("mgly_data"),
      r.r8("nald_data"),
      r.r8("hcooh_data"),
      r.r8("meco3h_data"),
      r.r8("meco2h_data"),
      r.r8("h2_data"),
      r.r8("meoh_data"),
      r.r8("msa_data"),
      r.r8("nh3_data"),
      r.r8("cs2_data"),
      r.r8("csul_data"),
      r.r8("h2s_data"),
      r.r8("so3_data"),
      r.r8("passive_o3_data"),
      r.r8("age_of_air_data"),
      r.r8("dms_data"),
      r.r8("so2_data"),
      r.r8("h2so4_data"),
      r.r8("dmso_data"),
      r.r8("monoterpene_data"),
      r.r8("secondary_organic_data"),
      r.r8("n_nuc_sol_data"),
      r.r8("nuc_sol_su_data"),
      r.r8("nuc_sol_om_data"),
      r.r8("n_ait_sol_data"),
      r.r8("ait_sol_su_data"),
      r.r8("ait_sol_bc_data"),
      r.r8("ait_sol_om_data"),
      r.r8("n_acc_sol_data"),
      r.r8("acc_sol_su_data"),
      r.r8("acc_sol_bc_data"),
      r.r8("acc_sol_om_data"),
      r.r8("acc_sol_ss_data"),
      r.r8("n_cor_sol_data"),
      r.r8("cor_sol_su_data"),
      r.r8("cor_sol_bc_data"),
      r.r8("cor_sol_om_data"),
      r.r8("cor_sol_ss_data"),
      r.r8("n_ait_ins_data"),
      r.r8("ait_ins_bc_data"),
      r.r8("ait_ins_om_data"),
      r.r8("n_acc_ins_data"),
      r.r8("acc_ins_du_data"),
      r.r8("n_cor_ins_data"),
      r.r8("cor_ins_du_data"),
      r.r8("tnuc_data"),
      lowest_cv_base,
      lowest_cv_top,
      cv_base,
      cv_top,
      pres_cv_base,
      pres_cv_top,
      pres_lowest_cv_base,
      pres_lowest_cv_top,
      lowest_cca_2d,
      entrain_up,
      entrain_down,
      detrain_up,
      detrain_down,
      massflux_up_half,
      r.i4s("ndf_w3"),
      r.i4s("undf_w3"),
      r.i4("map_w3"),
      r.i4s("ndf_wtheta"),
      r.i4s("undf_wtheta"),
      r.i4("map_wtheta"),
      r.i4s("ndf_ads1_cape_diluted"),
      r.i4s("undf_ads1_cape_diluted"),
      r.i4("map_ads1_cape_diluted"),
      r.i4s("ndf_ads2_bl_type_ind"),
      r.i4s("undf_ads2_bl_type_ind"),
      r.i4("map_ads2_bl_type_ind"),
      r.i4s("ndf_ads3_surf_interp"),
      r.i4s("undf_ads3_surf_interp"),
      r.i4("map_ads3_surf_interp"));
}

}  // namespace

LFRIC_KCAP_KERNEL("conv_comorph", run);

}  // namespace lfric::physics
