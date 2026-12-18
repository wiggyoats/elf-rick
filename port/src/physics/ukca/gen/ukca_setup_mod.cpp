// ukca_setup_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_setup_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/jules/modules/dust_parameters_mod.hpp"
#include "physics/ukca/modules/ukca_um_legacy_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_error_mod.hpp"
#include "physics/ukca/gen/ukca_constants_setup_mod.hpp"
#include "physics/ukca/gen/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/ukca_init.hpp"
#include "physics/ukca/gen/ukca_chem1_dat.hpp"
#include "physics/ukca/gen/asad_mod.hpp"
#include "physics/ukca/gen/asad_inrats.hpp"
#include "physics/ukca/gen/ukca_tracers_mod.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/ukca_config_defs_mod.hpp"
#include "physics/ukca/gen/ukca_diagnostics_init_mod.hpp"
#include "physics/ukca/gen/ukca_environment_req_mod.hpp"
#include "physics/ukca/gen/ukca_environment_mod.hpp"

namespace lfric::physics::uk {

// ukca_setup (ukca_setup_mod.f90 lines 52-1860)
void ukca_setup(int& error_code, int* row_length_p, int* rows_p, int* model_levels_p, int* bl_levels_p, int* nlev_ent_tr_mix_p, int* ntype_p, int* npft_p, int* i_brd_leaf_p, int* i_brd_leaf_dec_p, int* i_brd_leaf_eg_trop_p, int* i_brd_leaf_eg_temp_p, int* i_ndl_leaf_p, int* i_ndl_leaf_dec_p, int* i_ndl_leaf_eg_p, int* i_c3_grass_p, int* i_c3_crop_p, int* i_c3_pasture_p, int* i_c4_grass_p, int* i_c4_crop_p, int* i_c4_pasture_p, int* i_shrub_p, int* i_shrub_dec_p, int* i_shrub_eg_p, int* i_urban_p, int* i_lake_p, int* i_soil_p, int* i_ice_p, A1<int>* i_elev_ice_p, int* i_ukca_chem_p, int* fixed_tropopause_level_p, int* i_ageair_reset_method_p, int* max_ageair_reset_level_p, int* i_error_method_p, int* i_ukca_chem_version_p, int* nrsteps_p, int* chem_timestep_p, int* i_chem_timestep_halvings_p, int* dts0_p, int* nit_p, int* i_ukca_quasinewton_start_p, int* i_ukca_quasinewton_end_p, int* ukca_chem_seg_size_p, int* ukca_chem_full_chunk_size_p, int* nlev_above_trop_o3_env_p, int* nlev_ch4_stratloss_p, int* i_ukca_topboundary_p, int* i_ukca_hetconfig_p, int* i_inferno_emi_p, int* i_ukca_dms_flux_p, int* i_ukca_light_param_p, int* i_strat_lbc_source_p, int* i_primss_method_p, int* env_log_step_p, int* i_mode_nzts_p, int* ukca_mode_seg_size_p, int* i_mode_setup_p, int* i_mode_bln_param_method_p, int* i_mode_nucscav_p, int* i_ukca_activation_scheme_p, int* i_ukca_nwbins_p, int* i_ukca_tune_bc_p, int* i_photol_scheme_p, int* i_photol_scheme_off_p, int* i_photol_scheme_strat_only_p, int* i_photol_scheme_2d_p, int* i_photol_scheme_fastjx_p, double* dzsoil_layer1_p, double* timestep_p, double* max_ageair_reset_height_p, double* max_z_for_offline_chem_p, double* soa_yield_scaling_mt_p, double* soa_yield_scaling_isop_p, double* dry_depvel_so2_scaling_p, double* fastjx_prescutoff_p, double* mode_parfrac_p, double* seadms_ems_scaling_p, double* sea_salt_ems_scaling_p, double* marine_pom_ems_scaling_p, double* lightnox_scale_fac_p, double* anth_so2_ems_scaling_p, double* mode_activation_dryr_p, double* dry_depvel_acc_scaling_p, double* acc_cor_scav_scaling_p, double* mode_incld_so2_rfrac_p, double* biom_aer_ems_scaling_p, double* hno3_uptake_coeff_p, double* ph_fit_coeff_a_p, double* ph_fit_coeff_b_p, double* ph_fit_intercept_p, double* sigwmin_p, double* sigma_updraught_scaling_p, double* solinsol_hygro_ratio_p, double* const_rmol_p, double* const_tfs_p, double* const_rho_water_p, double* const_rhosea_p, double* const_lc_p, double* const_avogadro_p, double* const_boltzmann_p, double* const_rho_so4_p, lg* l_cal360_p, lg* l_ukca_chem_aero_p, lg* l_ukca_mode_p, lg* l_fix_tropopause_level_p, lg* l_ukca_ageair_p, lg* l_blankout_invalid_diags_p, lg* l_enable_diag_um_p, lg* l_ukca_persist_off_p, lg* l_timer_p, lg* l_ukca_emissions_off_p, lg* l_ukca_drydep_off_p, lg* l_ukca_wetdep_off_p, lg* l_ukca_scale_ppe_p, lg* l_ukca_asad_columns_p, lg* l_ukca_asad_full_p, lg* l_ukca_debug_asad_p, lg* l_ukca_intdd_p, lg* l_ukca_ddepo3_ocean_p, lg* l_ukca_ddep_lev1_p, lg* l_ukca_dry_dep_so2wet_p, lg* l_deposition_jules_p, lg* l_ukca_quasinewton_p, lg* l_tracer_lumping_p, lg* l_ukca_ro2_ntp_p, lg* l_ukca_ro2_perm_p, lg* l_ukca_intph_p, lg* l_ukca_scale_soa_yield_mt_p, lg* l_ukca_scale_soa_yield_isop_p, lg* l_ukca_het_psc_p, lg* l_ukca_limit_nat_p, lg* l_ukca_sa_clim_p, lg* l_ukca_trophet_p, lg* l_ukca_classic_hetchem_p, lg* l_use_photolysis_p, lg* l_ukca_ibvoc_p, lg* l_ukca_inferno_p, lg* l_ukca_inferno_ch4_p, lg* l_ukca_so2ems_expvolc_p, lg* l_ukca_so2ems_plumeria_p, lg* l_ukca_qch4inter_p, lg* l_ukca_emsdrvn_ch4_p, lg* l_ukca_enable_seadms_ems_p, lg* l_ukca_scale_seadms_ems_p, lg* l_ukca_linox_scaling_p, lg* l_support_ems_vertprof_p, lg* l_support_ems_gridbox_units_p, lg* l_suppress_ems_p, lg* l_ukca_h2o_feedback_p, lg* l_ukca_conserve_h_p, lg* l_param_conv_p, lg* l_ctile_p, lg* l_zon_av_ozone_p, lg* l_chem_environ_gas_scalars_p, lg* l_chem_environ_co2_fld_p, lg* l_ukca_prescribech4_p, lg* l_use_classic_so4_p, lg* l_use_classic_soot_p, lg* l_use_classic_ocff_p, lg* l_use_classic_biogenic_p, lg* l_use_classic_seasalt_p, lg* l_use_gridbox_volume_p, lg* l_use_gridbox_mass_p, lg* l_environ_rel_humid_p, lg* l_environ_z_top_p, lg* l_fix_ukca_cloud_frac_p, lg* l_fix_improve_drydep_p, lg* l_fix_drydep_so2_water_p, lg* l_fix_ukca_h2dd_x_p, lg* l_fix_ukca_offox_h2o_fac_p, lg* l_fix_ukca_h2so4_ystore_p, lg* l_fix_ukca_n2o5_h2o_p, lg* l_mode_bhn_on_p, lg* l_mode_bln_on_p, lg* l_ddepaer_p, lg* l_aero_rainout_p, lg* l_cv_rainout_p, lg* l_impc_scav_p, lg* l_dust_mp_slinn_impc_scav_p, lg* l_ukca_primss_p, lg* l_ukca_primsu_p, lg* l_ukca_primdu_p, lg* l_ukca_primbcoc_p, lg* l_ukca_prim_moc_p, lg* l_bcoc_bf_p, lg* l_bcoc_bm_p, lg* l_bcoc_ff_p, lg* l_ukca_scale_biom_aer_ems_p, lg* l_ukca_fine_no3_prod_p, lg* l_ukca_coarse_no3_prod_p, lg* l_no3_prod_in_aero_step_p, lg* l_ukca_scale_sea_salt_ems_p, lg* l_ukca_scale_marine_pom_ems_p, lg* l_ukca_mp_fragment_p, lg* l_ukca_mp_fibre_p, lg* l_ukca_radaer_p, lg* l_ntpreq_n_activ_sum_p, lg* l_ntpreq_dryd_nuc_sol_p, lg* l_ukca_sfix_p, lg* l_fix_neg_pvol_wat_p, lg* l_fix_ukca_impscav_p, lg* l_fix_nacl_density_p, lg* l_improve_aero_drydep_p, lg* l_fix_ukca_water_content_p, lg* l_fix_ukca_activate_pdf_p, lg* l_fix_ukca_activate_vert_rep_p, lg* l_bug_repro_tke_index_p, lg* l_dust_mp_ageing_p, lg* l_fix_ukca_hygroscopicities_p, lg* l_skip_const_setup_p, int* proc_bl_tracer_mix_p, int* proc_calc_ozonecol_p, int* proc_diag2d_copy_out_p, int* proc_diag3d_copy_out_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_ukca_chem_off;
  using ukca_config_specification_mod::i_ukca_chem_trop;
  using ukca_config_specification_mod::i_ukca_chem_raq;
  using ukca_config_specification_mod::i_ukca_chem_offline_be;
  using ukca_config_specification_mod::i_ukca_chem_tropisop;
  using ukca_config_specification_mod::i_ukca_chem_strattrop;
  using ukca_config_specification_mod::i_ukca_chem_strat;
  using ukca_config_specification_mod::i_ukca_chem_offline;
  using ukca_config_specification_mod::i_ukca_chem_cristrat;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::i_top_bc;
  using ukca_config_specification_mod::i_ukca_activation_off;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::i_dms_flux_off;
  using ukca_config_specification_mod::l_ukca_config_available;
  using ukca_config_specification_mod::bl_tracer_mix;
  using ukca_config_specification_mod::calc_ozonecol;
  using ukca_config_specification_mod::diag2d_copy_out;
  using ukca_config_specification_mod::diag3d_copy_out;
  using ukca_config_constants_mod::l_ukca_constants_available;
  using dust_parameters_mod::l_dust;
  using dust_parameters_mod::l_twobin_dust;
  using ukca_um_legacy_mod::l_um_infrastructure;
  using ukca_constants::l_ukca_diurnal_isopems;
  using asad_mod::advt;
  using asad_mod::speci;
  using asad_mod::ctype;
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_config_defs_mod::lbc_spec;
  using ukca_config_defs_mod::cfc_lumped;
  using ukca_error_mod::errcode_value_missing;
  using ukca_error_mod::i_error_method_abort;
  A1<int>& i_elev_ice = cm_opt(i_elev_ice_p);
  V1<int> ukca_chem_full_chunk_size{ukca_chem_full_chunk_size_p, 1};
  V1<double> solinsol_hygro_ratio{solinsol_hygro_ratio_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SETUP";
  [[maybe_unused]] int* error_code_ptr = nullptr;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] lg l_setup_constants = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_be_scheme_selected = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_nr_scheme_selected = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_strat_scheme_selected = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double sum_solinsol_hygro_ratio = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  using ukca_config_specification_mod::i_strat_lbc_off;
  using ukca_config_specification_mod::i_light_param_pr;
  using ukca_config_specification_mod::i_top_none;
  error_code_ptr = &error_code;
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((l_skip_const_setup_p != nullptr)) {
    l_setup_constants = (!(*l_skip_const_setup_p));
  } else {
    l_setup_constants = true;
  }
  if (l_setup_constants) {
    ukca_constants_setup((*error_code_ptr), const_rmol_p, const_tfs_p, const_rho_water_p, const_rhosea_p, const_lc_p, const_avogadro_p, const_boltzmann_p, const_rho_so4_p, &(*error_message_p), &(*error_routine_p));
  } else {
    if ((!l_ukca_constants_available)) {
      throw std::runtime_error("ukca_setup: lines 669-672 not ported (not run in the BOMEX reference)");
    }
  }
  if (((*error_code_ptr) > 0)) {
    return;
  }
  init_ukca_configuration();
  ukca_config.row_length = 1;
  ukca_config.rows = 1;
  ukca_config.model_levels = 1;
  if ((row_length_p != nullptr)) ukca_config.row_length = (*row_length_p);
  if ((rows_p != nullptr)) ukca_config.rows = (*rows_p);
  if ((model_levels_p != nullptr)) ukca_config.model_levels = (*model_levels_p);
  if ((timestep_p != nullptr)) ukca_config.timestep = (*timestep_p);
  ukca_config.i_ukca_chem = i_ukca_chem_off;
  ukca_config.i_error_method = i_error_method_abort;
  if ((i_ukca_chem_p != nullptr)) ukca_config.i_ukca_chem = (*i_ukca_chem_p);
  if ((l_ukca_ageair_p != nullptr)) ukca_config.l_ukca_ageair = (*l_ukca_ageair_p);
  if ((l_blankout_invalid_diags_p != nullptr)) ukca_config.l_blankout_invalid_diags = (*l_blankout_invalid_diags_p);
  if ((l_enable_diag_um_p != nullptr)) ukca_config.l_enable_diag_um = (*l_enable_diag_um_p);
  if ((l_ukca_persist_off_p != nullptr)) ukca_config.l_ukca_persist_off = (*l_ukca_persist_off_p);
  if ((l_ukca_mode_p != nullptr)) ukca_config.l_ukca_mode = (*l_ukca_mode_p);
  if ((l_timer_p != nullptr)) ukca_config.l_timer = (*l_timer_p);
  if ((i_error_method_p != nullptr)) ukca_config.i_error_method = (*i_error_method_p);
  if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
    ukca_config.bl_levels = 1;
    if ((bl_levels_p != nullptr)) ukca_config.bl_levels = (*bl_levels_p);
    if (((ukca_config.i_ukca_chem == i_ukca_chem_offline) || (ukca_config.i_ukca_chem == i_ukca_chem_offline_be))) {
      ukca_config.l_ukca_chem_aero = true;
    } else {
      if ((l_ukca_chem_aero_p != nullptr)) ukca_config.l_ukca_chem_aero = (*l_ukca_chem_aero_p);
    }
    if ((l_fix_tropopause_level_p != nullptr)) ukca_config.l_fix_tropopause_level = (*l_fix_tropopause_level_p);
    if (ukca_config.l_fix_tropopause_level) {
      ukca_config.fixed_tropopause_level = 1;
      if ((fixed_tropopause_level_p != nullptr)) ukca_config.fixed_tropopause_level = (*fixed_tropopause_level_p);
    }
    if ((l_ukca_emissions_off_p != nullptr)) ukca_config.l_ukca_emissions_off = (*l_ukca_emissions_off_p);
    if ((l_ukca_drydep_off_p != nullptr)) ukca_config.l_ukca_drydep_off = (*l_ukca_drydep_off_p);
    if ((l_ukca_wetdep_off_p != nullptr)) ukca_config.l_ukca_wetdep_off = (*l_ukca_wetdep_off_p);
  }
  if ((l_ukca_scale_ppe_p != nullptr)) ukca_config.l_ukca_scale_ppe = (*l_ukca_scale_ppe_p);
  if (ukca_config.l_ukca_ageair) {
    throw std::runtime_error("ukca_setup: lines 759-769 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.i_ukca_chem == i_ukca_chem_off)) {
    l_be_scheme_selected = false;
    l_nr_scheme_selected = false;
  } else if ((((ukca_config.i_ukca_chem == i_ukca_chem_trop) || (ukca_config.i_ukca_chem == i_ukca_chem_raq)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline_be))) {
    l_be_scheme_selected = true;
    l_nr_scheme_selected = false;
  } else {
    l_be_scheme_selected = false;
    l_nr_scheme_selected = true;
  }
  l_strat_scheme_selected = ((((ukca_config.i_ukca_chem == i_ukca_chem_strat) || (ukca_config.i_ukca_chem == i_ukca_chem_strattrop)) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat)));
  if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
    ukca_config.ntype = 0;
    ukca_config.npft = 0;
    if ((chem_timestep_p != nullptr)) ukca_config.chem_timestep = (*chem_timestep_p);
    if ((l_ukca_asad_columns_p != nullptr)) ukca_config.l_ukca_asad_columns = (*l_ukca_asad_columns_p);
    if ((l_ukca_asad_full_p != nullptr)) ukca_config.l_ukca_asad_full = (*l_ukca_asad_full_p);
    if ((l_ukca_debug_asad_p != nullptr)) ukca_config.l_ukca_debug_asad = (*l_ukca_debug_asad_p);
    if ((!(ukca_config.l_ukca_drydep_off))) {
      if ((l_ukca_intdd_p != nullptr)) ukca_config.l_ukca_intdd = (*l_ukca_intdd_p);
    }
    if ((l_ukca_intph_p != nullptr)) ukca_config.l_ukca_intph = (*l_ukca_intph_p);
    if (l_be_scheme_selected) {
      throw std::runtime_error("ukca_setup: lines 816-820 not ported (not run in the BOMEX reference)");
    } else if (l_nr_scheme_selected) {
      if ((i_ukca_chem_version_p != nullptr)) ukca_config.i_ukca_chem_version = (*i_ukca_chem_version_p);
      if ((nrsteps_p != nullptr)) ukca_config.nrsteps = (*nrsteps_p);
      if ((l_ukca_quasinewton_p != nullptr)) ukca_config.l_ukca_quasinewton = (*l_ukca_quasinewton_p);
      if (ukca_config.l_ukca_quasinewton) {
        if ((i_ukca_quasinewton_start_p != nullptr)) ukca_config.i_ukca_quasinewton_start = (*i_ukca_quasinewton_start_p);
        if ((i_ukca_quasinewton_end_p != nullptr)) ukca_config.i_ukca_quasinewton_end = (*i_ukca_quasinewton_end_p);
      }
      ukca_config.i_chem_timestep_halvings = 0;
      if ((i_chem_timestep_halvings_p != nullptr)) ukca_config.i_chem_timestep_halvings = (*i_chem_timestep_halvings_p);
    }
    if (ukca_config.l_ukca_asad_columns) {
      ukca_config.ukca_chem_seg_size = ukca_config.model_levels;
      if ((ukca_chem_seg_size_p != nullptr)) ukca_config.ukca_chem_seg_size = (*ukca_chem_seg_size_p);
    }
    if (ukca_config.l_ukca_asad_full) {
      throw std::runtime_error("ukca_setup: lines 856-859 not ported (not run in the BOMEX reference)");
    }
    if ((ukca_config.i_ukca_chem == i_ukca_chem_offline_be)) {
      throw std::runtime_error("ukca_setup: lines 864-865 not ported (not run in the BOMEX reference)");
    }
    if (((ukca_config.i_ukca_chem == i_ukca_chem_trop) || (ukca_config.i_ukca_chem == i_ukca_chem_raq))) {
      throw std::runtime_error("ukca_setup: lines 883-891 not ported (not run in the BOMEX reference)");
    }
    if (l_strat_scheme_selected) {
      ukca_config.l_tracer_lumping = true;
      ukca_config.i_ukca_topboundary = i_top_none;
      if ((l_tracer_lumping_p != nullptr)) ukca_config.l_tracer_lumping = (*l_tracer_lumping_p);
      if ((i_ukca_topboundary_p != nullptr)) ukca_config.i_ukca_topboundary = (*i_ukca_topboundary_p);
      if ((l_ukca_ro2_ntp_p != nullptr)) ukca_config.l_ukca_ro2_ntp = (*l_ukca_ro2_ntp_p);
      if ((l_ukca_ro2_perm_p != nullptr)) ukca_config.l_ukca_ro2_perm = (*l_ukca_ro2_perm_p);
    }
    if (ukca_config.l_ukca_intdd) {
      if ((ntype_p != nullptr)) ukca_config.ntype = (*ntype_p);
      if ((npft_p != nullptr)) ukca_config.npft = (*npft_p);
      if ((i_brd_leaf_p != nullptr)) ukca_config.i_brd_leaf = (*i_brd_leaf_p);
      if ((i_brd_leaf_dec_p != nullptr)) ukca_config.i_brd_leaf_dec = (*i_brd_leaf_dec_p);
      if ((i_brd_leaf_eg_trop_p != nullptr)) ukca_config.i_brd_leaf_eg_trop = (*i_brd_leaf_eg_trop_p);
      if ((i_brd_leaf_eg_temp_p != nullptr)) ukca_config.i_brd_leaf_eg_temp = (*i_brd_leaf_eg_temp_p);
      if ((i_ndl_leaf_p != nullptr)) ukca_config.i_ndl_leaf = (*i_ndl_leaf_p);
      if ((i_ndl_leaf_dec_p != nullptr)) ukca_config.i_ndl_leaf_dec = (*i_ndl_leaf_dec_p);
      if ((i_ndl_leaf_eg_p != nullptr)) ukca_config.i_ndl_leaf_eg = (*i_ndl_leaf_eg_p);
      if ((i_c3_grass_p != nullptr)) ukca_config.i_c3_grass = (*i_c3_grass_p);
      if ((i_c3_crop_p != nullptr)) ukca_config.i_c3_crop = (*i_c3_crop_p);
      if ((i_c3_pasture_p != nullptr)) ukca_config.i_c3_pasture = (*i_c3_pasture_p);
      if ((i_c4_grass_p != nullptr)) ukca_config.i_c4_grass = (*i_c4_grass_p);
      if ((i_c4_crop_p != nullptr)) ukca_config.i_c4_crop = (*i_c4_crop_p);
      if ((i_c4_pasture_p != nullptr)) ukca_config.i_c4_pasture = (*i_c4_pasture_p);
      if ((i_shrub_p != nullptr)) ukca_config.i_shrub = (*i_shrub_p);
      if ((i_shrub_dec_p != nullptr)) ukca_config.i_shrub_dec = (*i_shrub_dec_p);
      if ((i_shrub_eg_p != nullptr)) ukca_config.i_shrub_eg = (*i_shrub_eg_p);
      if ((i_urban_p != nullptr)) ukca_config.i_urban = (*i_urban_p);
      if ((i_lake_p != nullptr)) ukca_config.i_lake = (*i_lake_p);
      if ((i_soil_p != nullptr)) ukca_config.i_soil = (*i_soil_p);
      if ((i_ice_p != nullptr)) ukca_config.i_ice = (*i_ice_p);
      if ((i_elev_ice_p != nullptr)) copy_config_vector_integer(i_elev_ice, ukca_config.i_elev_ice);
      if ((dzsoil_layer1_p != nullptr)) ukca_config.dzsoil_layer1 = (*dzsoil_layer1_p);
      if ((l_ukca_ddepo3_ocean_p != nullptr)) ukca_config.l_ukca_ddepo3_ocean = (*l_ukca_ddepo3_ocean_p);
      if ((l_ukca_ddep_lev1_p != nullptr)) ukca_config.l_ukca_ddep_lev1 = (*l_ukca_ddep_lev1_p);
      if ((l_ukca_dry_dep_so2wet_p != nullptr)) ukca_config.l_ukca_dry_dep_so2wet = (*l_ukca_dry_dep_so2wet_p);
      if ((l_deposition_jules_p != nullptr)) ukca_config.l_deposition_jules = (*l_deposition_jules_p);
    }
    if (ukca_config.l_ukca_intph) {
      throw std::runtime_error("ukca_setup: lines 954-957 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_chem_aero) {
      if ((l_ukca_scale_soa_yield_mt_p != nullptr)) ukca_config.l_ukca_scale_soa_yield_mt = (*l_ukca_scale_soa_yield_mt_p);
      if (ukca_config.l_ukca_scale_soa_yield_mt) {
        if ((soa_yield_scaling_mt_p != nullptr)) ukca_config.soa_yield_scaling_mt = (*soa_yield_scaling_mt_p);
      }
      if ((l_ukca_scale_soa_yield_isop_p != nullptr)) ukca_config.l_ukca_scale_soa_yield_isop = (*l_ukca_scale_soa_yield_isop_p);
      if (ukca_config.l_ukca_scale_soa_yield_isop) {
        throw std::runtime_error("ukca_setup: lines 971-972 not ported (not run in the BOMEX reference)");
      }
    }
    if (ukca_config.l_ukca_scale_ppe) {
      throw std::runtime_error("ukca_setup: lines 978-979 not ported (not run in the BOMEX reference)");
    }
    if ((l_ukca_het_psc_p != nullptr)) ukca_config.l_ukca_het_psc = (*l_ukca_het_psc_p);
    if ((l_ukca_trophet_p != nullptr)) ukca_config.l_ukca_trophet = (*l_ukca_trophet_p);
    if ((l_ukca_classic_hetchem_p != nullptr)) ukca_config.l_ukca_classic_hetchem = (*l_ukca_classic_hetchem_p);
    if (ukca_config.l_ukca_het_psc) {
      throw std::runtime_error("ukca_setup: lines 993-999 not ported (not run in the BOMEX reference)");
    }
    if ((l_use_photolysis_p != nullptr)) ukca_config.l_use_photolysis = (*l_use_photolysis_p);
  }
  if ((((((ukca_config.i_ukca_chem != i_ukca_chem_off) && (!ukca_config.l_ukca_emissions_off))) || (ukca_config.i_ukca_topboundary >= i_top_bc)) || ukca_config.l_use_photolysis)) {
    if ((l_cal360_p != nullptr)) ukca_config.l_cal360 = (*l_cal360_p);
  }
  if (((ukca_config.i_ukca_chem != i_ukca_chem_off) && (!ukca_config.l_ukca_emissions_off))) {
    ukca_config.nlev_ent_tr_mix = 0;
    ukca_config.i_ukca_dms_flux = i_dms_flux_off;
    if ((l_ukca_ibvoc_p != nullptr)) ukca_config.l_ukca_ibvoc = (*l_ukca_ibvoc_p);
    if ((l_ukca_inferno_p != nullptr)) ukca_config.l_ukca_inferno = (*l_ukca_inferno_p);
    if ((l_ukca_so2ems_expvolc_p != nullptr)) ukca_config.l_ukca_so2ems_expvolc = (*l_ukca_so2ems_expvolc_p);
    if ((l_ukca_qch4inter_p != nullptr)) ukca_config.l_ukca_qch4inter = (*l_ukca_qch4inter_p);
    if ((l_ukca_emsdrvn_ch4_p != nullptr)) ukca_config.l_ukca_emsdrvn_ch4 = (*l_ukca_emsdrvn_ch4_p);
    if ((l_support_ems_vertprof_p != nullptr)) ukca_config.l_support_ems_vertprof = (*l_support_ems_vertprof_p);
    if ((l_support_ems_gridbox_units_p != nullptr)) ukca_config.l_support_ems_gridbox_units = (*l_support_ems_gridbox_units_p);
    if ((l_suppress_ems_p != nullptr)) ukca_config.l_suppress_ems = (*l_suppress_ems_p);
    if (ukca_config.l_ukca_so2ems_expvolc) {
      throw std::runtime_error("ukca_setup: lines 1041-1042 not ported (not run in the BOMEX reference)");
    }
    if (((ukca_config.i_ukca_chem == i_ukca_chem_offline) || (ukca_config.i_ukca_chem == i_ukca_chem_offline_be))) {
      ukca_config.i_ukca_light_param = i_light_param_off;
    } else {
      ukca_config.i_ukca_light_param = i_light_param_pr;
      if ((i_ukca_light_param_p != nullptr)) ukca_config.i_ukca_light_param = (*i_ukca_light_param_p);
    }
    if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
      if ((l_ukca_linox_scaling_p != nullptr)) ukca_config.l_ukca_linox_scaling = (*l_ukca_linox_scaling_p);
    }
    if (ukca_config.l_ukca_inferno) {
      throw std::runtime_error("ukca_setup: lines 1065-1067 not ported (not run in the BOMEX reference)");
    }
    if ((l_ukca_enable_seadms_ems_p != nullptr)) {
      if ((*l_ukca_enable_seadms_ems_p)) {
        ukca_config.l_ukca_enable_seadms_ems = true;
        if ((i_ukca_dms_flux_p != nullptr)) ukca_config.i_ukca_dms_flux = (*i_ukca_dms_flux_p);
      }
    } else {
      throw std::runtime_error("ukca_setup: lines 1082-1082 not ported (not run in the BOMEX reference)");
    }
    if ((ukca_config.i_ukca_dms_flux != i_dms_flux_off)) {
      if ((l_ukca_scale_seadms_ems_p != nullptr)) ukca_config.l_ukca_scale_seadms_ems = (*l_ukca_scale_seadms_ems_p);
    }
    if (ukca_config.l_ukca_chem_aero) {
      if ((mode_parfrac_p != nullptr)) ukca_config.mode_parfrac = (*mode_parfrac_p);
    }
    if (ukca_config.l_ukca_scale_seadms_ems) {
      throw std::runtime_error("ukca_setup: lines 1096-1097 not ported (not run in the BOMEX reference)");
    }
    if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
      if ((lightnox_scale_fac_p != nullptr)) ukca_config.lightnox_scale_fac = (*lightnox_scale_fac_p);
    }
    if (((!ukca_config.l_suppress_ems) && (nlev_ent_tr_mix_p != nullptr))) ukca_config.nlev_ent_tr_mix = (*nlev_ent_tr_mix_p);
    if (ukca_config.l_ukca_scale_ppe) {
      throw std::runtime_error("ukca_setup: lines 1111-1112 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
    if ((l_ukca_h2o_feedback_p != nullptr)) ukca_config.l_ukca_h2o_feedback = (*l_ukca_h2o_feedback_p);
    if (ukca_config.l_ukca_h2o_feedback) {
      throw std::runtime_error("ukca_setup: lines 1125-1126 not ported (not run in the BOMEX reference)");
    }
  }
  ukca_config.env_log_step = 1;
  if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
    if (((!ukca_config.l_ukca_wetdep_off) || l_strat_scheme_selected)) {
      if ((l_param_conv_p != nullptr)) ukca_config.l_param_conv = (*l_param_conv_p);
    }
    if ((l_chem_environ_gas_scalars_p != nullptr)) ukca_config.l_chem_environ_gas_scalars = (*l_chem_environ_gas_scalars_p);
    if ((l_chem_environ_co2_fld_p != nullptr)) ukca_config.l_chem_environ_co2_fld = (*l_chem_environ_co2_fld_p);
    if ((!ukca_config.l_ukca_emissions_off)) {
      if ((l_ukca_prescribech4_p != nullptr)) ukca_config.l_ukca_prescribech4 = (*l_ukca_prescribech4_p);
    }
    if ((ukca_config.l_ukca_classic_hetchem || ukca_config.l_ukca_sa_clim)) {
      throw std::runtime_error("ukca_setup: lines 1153-1154 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_classic_hetchem) {
      throw std::runtime_error("ukca_setup: lines 1158-1165 not ported (not run in the BOMEX reference)");
    }
    if ((((((ukca_config.i_ukca_chem == i_ukca_chem_strattrop) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline_be)) || ukca_config.l_enable_diag_um)) {
      if ((l_use_gridbox_volume_p != nullptr)) ukca_config.l_use_gridbox_volume = (*l_use_gridbox_volume_p);
    }
    if (((ukca_config.l_enable_diag_um || ukca_config.l_ukca_mode) || ((l_strat_scheme_selected && (!ukca_config.l_ukca_emissions_off))))) {
      if ((l_use_gridbox_mass_p != nullptr)) ukca_config.l_use_gridbox_mass = (*l_use_gridbox_mass_p);
    }
    if ((l_environ_rel_humid_p != nullptr)) ukca_config.l_environ_rel_humid = (*l_environ_rel_humid_p);
  }
  if ((l_environ_z_top_p != nullptr)) ukca_config.l_environ_z_top = (*l_environ_z_top_p);
  if ((env_log_step_p != nullptr)) ukca_config.env_log_step = (*env_log_step_p);
  if ((((ukca_config.i_ukca_chem == i_ukca_chem_trop) || (ukca_config.i_ukca_chem == i_ukca_chem_raq)) || (ukca_config.i_ukca_chem == i_ukca_chem_tropisop))) {
    throw std::runtime_error("ukca_setup: lines 1200-1200 not ported (not run in the BOMEX reference)");
  }
  if ((l_strat_scheme_selected && (!ukca_config.l_ukca_emissions_off))) {
    ukca_config.i_strat_lbc_source = i_strat_lbc_off;
    if ((i_strat_lbc_source_p != nullptr)) ukca_config.i_strat_lbc_source = (*i_strat_lbc_source_p);
  }
  if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
    ukca_config.l_fix_ukca_cloud_frac = true;
    if (((l_fix_ukca_cloud_frac_p != nullptr) && l_um_infrastructure)) ukca_config.l_fix_ukca_cloud_frac = (*l_fix_ukca_cloud_frac_p);
  }
  if (ukca_config.l_ukca_intdd) {
    ukca_config.l_fix_improve_drydep = true;
    ukca_config.l_fix_ukca_h2dd_x = true;
    if ((l_fix_improve_drydep_p != nullptr)) ukca_config.l_fix_improve_drydep = (*l_fix_improve_drydep_p);
    if ((l_fix_ukca_h2dd_x_p != nullptr)) ukca_config.l_fix_ukca_h2dd_x = (*l_fix_ukca_h2dd_x_p);
    if ((((((ukca_config.ntype == 13) || (ukca_config.ntype == 17)) || (ukca_config.ntype == 27))) && ((!ukca_config.l_ukca_dry_dep_so2wet)))) {
      throw std::runtime_error("ukca_setup: lines 1241-1243 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ukca_config.i_ukca_chem == i_ukca_chem_offline_be)) {
    throw std::runtime_error("ukca_setup: lines 1251-1253 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_mode && l_nr_scheme_selected)) {
    ukca_config.l_fix_ukca_h2so4_ystore = true;
    if ((l_fix_ukca_h2so4_ystore_p != nullptr)) ukca_config.l_fix_ukca_h2so4_ystore = (*l_fix_ukca_h2so4_ystore_p);
  }
  if (((ukca_config.i_ukca_chem == i_ukca_chem_strattrop) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat))) {
    ukca_config.l_fix_ukca_n2o5_h2o = true;
    if ((l_fix_ukca_n2o5_h2o_p != nullptr)) ukca_config.l_fix_ukca_n2o5_h2o = (*l_fix_ukca_n2o5_h2o_p);
  }
  if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
    ukca_config.i_photol_scheme = 0;
    ukca_config.i_photol_scheme_off = 0;
    if ((i_photol_scheme_p != nullptr)) {
      ukca_config.i_photol_scheme = (*i_photol_scheme_p);
      if ((i_photol_scheme_off_p != nullptr)) {
        ukca_config.i_photol_scheme_off = (*i_photol_scheme_off_p);
      } else {
        (*error_code_ptr) = errcode_value_missing;
      }
      if ((i_photol_scheme_strat_only_p != nullptr)) {
        ukca_config.i_photol_scheme_strat_only = (*i_photol_scheme_strat_only_p);
      } else {
        (*error_code_ptr) = errcode_value_missing;
      }
      if ((i_photol_scheme_2d_p != nullptr)) {
        ukca_config.i_photol_scheme_2d = (*i_photol_scheme_2d_p);
      } else {
        (*error_code_ptr) = errcode_value_missing;
      }
      if ((i_photol_scheme_fastjx_p != nullptr)) {
        ukca_config.i_photol_scheme_fastjx = (*i_photol_scheme_fastjx_p);
      } else {
        (*error_code_ptr) = errcode_value_missing;
      }
      if (((*error_code_ptr) > 0)) {
        throw std::runtime_error("ukca_setup: lines 1306-1312 not ported (not run in the BOMEX reference)");
      }
    }
  }
  if (ukca_config.l_ukca_mode) {
    if ((ukca_config.i_ukca_chem != i_ukca_chem_off)) {
      glomap_config.ukca_mode_seg_size = (ukca_config.row_length * ukca_config.rows);
      glomap_config.l_mode_bhn_on = true;
      if ((i_mode_nzts_p != nullptr)) glomap_config.i_mode_nzts = (*i_mode_nzts_p);
      if ((ukca_mode_seg_size_p != nullptr)) glomap_config.ukca_mode_seg_size = (*ukca_mode_seg_size_p);
      if ((i_mode_setup_p != nullptr)) glomap_config.i_mode_setup = (*i_mode_setup_p);
      if ((l_mode_bhn_on_p != nullptr)) glomap_config.l_mode_bhn_on = (*l_mode_bhn_on_p);
      if ((mode_activation_dryr_p != nullptr)) glomap_config.mode_activation_dryr = (*mode_activation_dryr_p);
      if ((l_dust_mp_ageing_p != nullptr)) glomap_config.l_dust_mp_ageing = (*l_dust_mp_ageing_p);
      if (ukca_config.l_ukca_scale_ppe) {
        throw std::runtime_error("ukca_setup: lines 1342-1346 not ported (not run in the BOMEX reference)");
      }
      if ((solinsol_hygro_ratio_p != nullptr)) {
        for (int _i1 = glomap_config.solinsol_hygro_ratio.lb(1); _i1 <= glomap_config.solinsol_hygro_ratio.ub(1); ++_i1)
          glomap_config.solinsol_hygro_ratio(_i1) = solinsol_hygro_ratio((_i1 - (glomap_config.solinsol_hygro_ratio.lb(1)) + (1)));
      }
      if ((!(ukca_config.l_ukca_drydep_off))) {
        glomap_config.l_ddepaer = true;
        if ((l_ddepaer_p != nullptr)) glomap_config.l_ddepaer = (*l_ddepaer_p);
      }
      glomap_config.mode_incld_so2_rfrac = 0.0;
      if ((!(ukca_config.l_ukca_wetdep_off))) {
        glomap_config.l_aero_rainout = true;
        glomap_config.l_impc_scav = true;
        if ((mode_incld_so2_rfrac_p != nullptr)) glomap_config.mode_incld_so2_rfrac = (*mode_incld_so2_rfrac_p);
        if ((l_aero_rainout_p != nullptr)) glomap_config.l_aero_rainout = (*l_aero_rainout_p);
        if ((l_impc_scav_p != nullptr)) glomap_config.l_impc_scav = (*l_impc_scav_p);
        glomap_config.i_mode_nucscav = 3;
        glomap_config.l_cv_rainout = true;
        if ((l_cv_rainout_p != nullptr)) glomap_config.l_cv_rainout = (*l_cv_rainout_p);
        if ((i_mode_nucscav_p != nullptr)) glomap_config.i_mode_nucscav = (*i_mode_nucscav_p);
        if (glomap_config.l_impc_scav) {
          glomap_config.l_dust_mp_slinn_impc_scav = true;
          if ((l_dust_mp_slinn_impc_scav_p != nullptr)) glomap_config.l_dust_mp_slinn_impc_scav = (*l_dust_mp_slinn_impc_scav_p);
        }
      }
      if (glomap_config.l_mode_bhn_on) {
        glomap_config.l_mode_bln_on = true;
        glomap_config.i_mode_bln_param_method = 1;
        if ((l_mode_bln_on_p != nullptr)) glomap_config.l_mode_bln_on = (*l_mode_bln_on_p);
        if ((i_mode_bln_param_method_p != nullptr)) glomap_config.i_mode_bln_param_method = (*i_mode_bln_param_method_p);
      }
      if ((!ukca_config.l_ukca_emissions_off)) {
        if ((l_ukca_primss_p != nullptr)) glomap_config.l_ukca_primss = (*l_ukca_primss_p);
        if ((l_ukca_primsu_p != nullptr)) glomap_config.l_ukca_primsu = (*l_ukca_primsu_p);
        if ((l_ukca_primdu_p != nullptr)) glomap_config.l_ukca_primdu = (*l_ukca_primdu_p);
        if ((l_ukca_primbcoc_p != nullptr)) glomap_config.l_ukca_primbcoc = (*l_ukca_primbcoc_p);
        if (glomap_config.l_ukca_primbcoc) {
          if ((l_ukca_prim_moc_p != nullptr)) glomap_config.l_ukca_prim_moc = (*l_ukca_prim_moc_p);
          if ((l_bcoc_bf_p != nullptr)) glomap_config.l_bcoc_bf = (*l_bcoc_bf_p);
          if ((l_bcoc_bm_p != nullptr)) glomap_config.l_bcoc_bm = (*l_bcoc_bm_p);
          if ((l_bcoc_ff_p != nullptr)) glomap_config.l_bcoc_ff = (*l_bcoc_ff_p);
          if ((l_ukca_scale_biom_aer_ems_p != nullptr)) glomap_config.l_ukca_scale_biom_aer_ems = (*l_ukca_scale_biom_aer_ems_p);
        }
        if (glomap_config.l_ukca_primss) {
          if ((l_ukca_scale_sea_salt_ems_p != nullptr)) glomap_config.l_ukca_scale_sea_salt_ems = (*l_ukca_scale_sea_salt_ems_p);
          if ((i_primss_method_p != nullptr)) glomap_config.i_primss_method = (*i_primss_method_p);
        }
        if (((glomap_config.l_ukca_prim_moc && glomap_config.l_ukca_primbcoc) && glomap_config.l_ukca_primss)) {
          if ((l_ukca_scale_marine_pom_ems_p != nullptr)) glomap_config.l_ukca_scale_marine_pom_ems = (*l_ukca_scale_marine_pom_ems_p);
        }
        if (glomap_config.l_ukca_scale_biom_aer_ems) {
          if ((biom_aer_ems_scaling_p != nullptr)) glomap_config.biom_aer_ems_scaling = (*biom_aer_ems_scaling_p);
        }
        if (glomap_config.l_ukca_scale_sea_salt_ems) {
          throw std::runtime_error("ukca_setup: lines 1458-1459 not ported (not run in the BOMEX reference)");
        }
        if (glomap_config.l_ukca_scale_marine_pom_ems) {
          throw std::runtime_error("ukca_setup: lines 1463-1464 not ported (not run in the BOMEX reference)");
        }
      }
      if ((l_ukca_fine_no3_prod_p != nullptr)) glomap_config.l_ukca_fine_no3_prod = (*l_ukca_fine_no3_prod_p);
      if ((l_ukca_coarse_no3_prod_p != nullptr)) glomap_config.l_ukca_coarse_no3_prod = (*l_ukca_coarse_no3_prod_p);
      if ((l_no3_prod_in_aero_step_p != nullptr)) glomap_config.l_no3_prod_in_aero_step = (*l_no3_prod_in_aero_step_p);
      if ((hno3_uptake_coeff_p != nullptr)) glomap_config.hno3_uptake_coeff = (*hno3_uptake_coeff_p);
      if ((l_ukca_mp_fragment_p != nullptr)) glomap_config.l_ukca_mp_fragment = (*l_ukca_mp_fragment_p);
      if ((l_ukca_mp_fibre_p != nullptr)) glomap_config.l_ukca_mp_fibre = (*l_ukca_mp_fibre_p);
      if ((l_ukca_radaer_p != nullptr)) glomap_config.l_ukca_radaer = (*l_ukca_radaer_p);
      if (glomap_config.l_ukca_radaer) {
        if ((i_ukca_tune_bc_p != nullptr)) glomap_config.i_ukca_tune_bc = (*i_ukca_tune_bc_p);
      }
      glomap_config.i_ukca_activation_scheme = i_ukca_activation_off;
      if ((i_ukca_activation_scheme_p != nullptr)) glomap_config.i_ukca_activation_scheme = (*i_ukca_activation_scheme_p);
      if ((glomap_config.i_ukca_activation_scheme != i_ukca_activation_off)) {
        if ((l_ntpreq_n_activ_sum_p != nullptr)) glomap_config.l_ntpreq_n_activ_sum = (*l_ntpreq_n_activ_sum_p);
        if ((l_ntpreq_dryd_nuc_sol_p != nullptr)) glomap_config.l_ntpreq_dryd_nuc_sol = (*l_ntpreq_dryd_nuc_sol_p);
        if ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) {
          glomap_config.sigwmin = 0.01;
          if ((i_ukca_nwbins_p != nullptr)) glomap_config.i_ukca_nwbins = (*i_ukca_nwbins_p);
          if ((sigwmin_p != nullptr)) glomap_config.sigwmin = (*sigwmin_p);
          if ((l_ukca_sfix_p != nullptr)) glomap_config.l_ukca_sfix = (*l_ukca_sfix_p);
        }
      }
      if (ukca_config.l_ukca_scale_ppe) {
        throw std::runtime_error("ukca_setup: lines 1521-1522 not ported (not run in the BOMEX reference)");
      }
      glomap_config.l_fix_neg_pvol_wat = true;
      glomap_config.l_fix_nacl_density = true;
      if ((l_fix_neg_pvol_wat_p != nullptr)) glomap_config.l_fix_neg_pvol_wat = (*l_fix_neg_pvol_wat_p);
      if (glomap_config.l_impc_scav) {
        glomap_config.l_fix_ukca_impscav = true;
        if ((l_fix_ukca_impscav_p != nullptr)) glomap_config.l_fix_ukca_impscav = (*l_fix_ukca_impscav_p);
      }
      if ((l_fix_nacl_density_p != nullptr)) glomap_config.l_fix_nacl_density = (*l_fix_nacl_density_p);
      if (glomap_config.l_ddepaer) {
        if ((l_improve_aero_drydep_p != nullptr)) glomap_config.l_improve_aero_drydep = (*l_improve_aero_drydep_p);
      }
      if ((l_fix_ukca_water_content_p != nullptr)) glomap_config.l_fix_ukca_water_content = (*l_fix_ukca_water_content_p);
      if ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) {
        glomap_config.l_fix_ukca_activate_pdf = true;
        glomap_config.l_fix_ukca_activate_vert_rep = true;
        if ((l_fix_ukca_activate_pdf_p != nullptr)) glomap_config.l_fix_ukca_activate_pdf = (*l_fix_ukca_activate_pdf_p);
        if ((l_fix_ukca_activate_vert_rep_p != nullptr)) glomap_config.l_fix_ukca_activate_vert_rep = (*l_fix_ukca_activate_vert_rep_p);
        if ((l_bug_repro_tke_index_p != nullptr)) glomap_config.l_bug_repro_tke_index = (*l_bug_repro_tke_index_p);
      }
      if ((l_fix_ukca_hygroscopicities_p != nullptr)) glomap_config.l_fix_ukca_hygroscopicities = (*l_fix_ukca_hygroscopicities_p);
    } else {
      ukca_config.bl_levels = 1;
      if ((bl_levels_p != nullptr)) ukca_config.bl_levels = (*bl_levels_p);
      if ((chem_timestep_p != nullptr)) ukca_config.chem_timestep = (*chem_timestep_p);
      ukca_config.l_ukca_chem_aero = false;
      if ((l_fix_tropopause_level_p != nullptr)) ukca_config.l_fix_tropopause_level = (*l_fix_tropopause_level_p);
      if (ukca_config.l_fix_tropopause_level) {
        ukca_config.fixed_tropopause_level = 1;
        if ((fixed_tropopause_level_p != nullptr)) ukca_config.fixed_tropopause_level = (*fixed_tropopause_level_p);
      }
      if ((l_ukca_emissions_off_p != nullptr)) ukca_config.l_ukca_emissions_off = (*l_ukca_emissions_off_p);
      if ((l_ukca_drydep_off_p != nullptr)) ukca_config.l_ukca_drydep_off = (*l_ukca_drydep_off_p);
      if ((l_ukca_wetdep_off_p != nullptr)) ukca_config.l_ukca_wetdep_off = (*l_ukca_wetdep_off_p);
      if ((l_support_ems_gridbox_units_p != nullptr)) ukca_config.l_support_ems_gridbox_units = (*l_support_ems_gridbox_units_p);
      if ((l_suppress_ems_p != nullptr)) ukca_config.l_suppress_ems = (*l_suppress_ems_p);
      ukca_config.i_ukca_light_param = i_light_param_off;
      if ((l_use_gridbox_volume_p != nullptr)) ukca_config.l_use_gridbox_volume = (*l_use_gridbox_volume_p);
      ukca_config.nlev_ent_tr_mix = 0;
      ukca_config.i_ukca_dms_flux = i_dms_flux_off;
      if (((!ukca_config.l_suppress_ems) && (nlev_ent_tr_mix_p != nullptr))) ukca_config.nlev_ent_tr_mix = (*nlev_ent_tr_mix_p);
      if ((!ukca_config.l_ukca_wetdep_off)) {
        if ((l_param_conv_p != nullptr)) ukca_config.l_param_conv = (*l_param_conv_p);
      }
      if ((l_use_gridbox_mass_p != nullptr)) ukca_config.l_use_gridbox_mass = (*l_use_gridbox_mass_p);
      ukca_config.l_fix_ukca_cloud_frac = true;
      if ((l_fix_ukca_cloud_frac_p != nullptr)) ukca_config.l_fix_ukca_cloud_frac = (*l_fix_ukca_cloud_frac_p);
      if ((l_environ_rel_humid_p != nullptr)) ukca_config.l_environ_rel_humid = (*l_environ_rel_humid_p);
      if (ukca_config.l_ukca_scale_ppe) {
        throw std::runtime_error("ukca_setup: lines 1623-1627 not ported (not run in the BOMEX reference)");
      }
      glomap_config.ukca_mode_seg_size = (ukca_config.row_length * ukca_config.rows);
      glomap_config.l_mode_bhn_on = false;
      glomap_config.l_mode_bln_on = false;
      if ((i_mode_nzts_p != nullptr)) glomap_config.i_mode_nzts = (*i_mode_nzts_p);
      if ((ukca_mode_seg_size_p != nullptr)) glomap_config.ukca_mode_seg_size = (*ukca_mode_seg_size_p);
      if ((i_mode_setup_p != nullptr)) glomap_config.i_mode_setup = (*i_mode_setup_p);
      if ((l_dust_mp_ageing_p != nullptr)) glomap_config.l_dust_mp_ageing = (*l_dust_mp_ageing_p);
      if ((!(ukca_config.l_ukca_drydep_off))) {
        glomap_config.l_ddepaer = true;
        if ((l_ddepaer_p != nullptr)) glomap_config.l_ddepaer = (*l_ddepaer_p);
      }
      if ((!(ukca_config.l_ukca_wetdep_off))) {
        glomap_config.l_aero_rainout = true;
        glomap_config.l_impc_scav = true;
        if ((mode_incld_so2_rfrac_p != nullptr)) glomap_config.mode_incld_so2_rfrac = (*mode_incld_so2_rfrac_p);
        if ((l_aero_rainout_p != nullptr)) glomap_config.l_aero_rainout = (*l_aero_rainout_p);
        if ((l_impc_scav_p != nullptr)) glomap_config.l_impc_scav = (*l_impc_scav_p);
        glomap_config.i_mode_nucscav = 3;
        glomap_config.l_cv_rainout = true;
        if ((l_cv_rainout_p != nullptr)) glomap_config.l_cv_rainout = (*l_cv_rainout_p);
        if ((i_mode_nucscav_p != nullptr)) glomap_config.i_mode_nucscav = (*i_mode_nucscav_p);
        if (glomap_config.l_impc_scav) {
          glomap_config.l_dust_mp_slinn_impc_scav = true;
          if ((l_dust_mp_slinn_impc_scav_p != nullptr)) glomap_config.l_dust_mp_slinn_impc_scav = (*l_dust_mp_slinn_impc_scav_p);
        }
      }
      if ((!ukca_config.l_ukca_emissions_off)) {
        if ((l_ukca_primdu_p != nullptr)) glomap_config.l_ukca_primdu = (*l_ukca_primdu_p);
      }
      if ((l_ukca_radaer_p != nullptr)) glomap_config.l_ukca_radaer = (*l_ukca_radaer_p);
      if (glomap_config.l_ukca_radaer) {
        throw std::runtime_error("ukca_setup: lines 1673-1674 not ported (not run in the BOMEX reference)");
      }
      glomap_config.i_ukca_activation_scheme = i_ukca_activation_off;
      if (ukca_config.l_ukca_scale_ppe) {
        throw std::runtime_error("ukca_setup: lines 1679-1680 not ported (not run in the BOMEX reference)");
      }
      glomap_config.l_fix_neg_pvol_wat = true;
      glomap_config.l_fix_nacl_density = true;
      if ((l_fix_neg_pvol_wat_p != nullptr)) glomap_config.l_fix_neg_pvol_wat = (*l_fix_neg_pvol_wat_p);
      if (glomap_config.l_impc_scav) {
        glomap_config.l_fix_ukca_impscav = true;
        if ((l_fix_ukca_impscav_p != nullptr)) glomap_config.l_fix_ukca_impscav = (*l_fix_ukca_impscav_p);
      }
      if (glomap_config.l_ddepaer) {
        if ((l_improve_aero_drydep_p != nullptr)) glomap_config.l_improve_aero_drydep = (*l_improve_aero_drydep_p);
      }
      if ((l_fix_ukca_water_content_p != nullptr)) glomap_config.l_fix_ukca_water_content = (*l_fix_ukca_water_content_p);
      if ((!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems)))) {
        if ((proc_bl_tracer_mix_p != nullptr)) bl_tracer_mix = &(*proc_bl_tracer_mix_p);
      }
    }
  }
  if ((((((ukca_config.l_ukca_intdd || glomap_config.l_ddepaer) || ukca_config.l_ukca_qch4inter) || ukca_config.l_ukca_ibvoc) || ukca_config.l_ukca_inferno) || glomap_config.l_ukca_primss)) {
    if ((l_ctile_p != nullptr)) ukca_config.l_ctile = (*l_ctile_p);
  }
  if (((ukca_config.i_ukca_chem != i_ukca_chem_off) && (!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems))))) {
    if ((proc_bl_tracer_mix_p != nullptr)) bl_tracer_mix = &(*proc_bl_tracer_mix_p);
  }
  if ((proc_calc_ozonecol_p != nullptr)) calc_ozonecol = &(*proc_calc_ozonecol_p);
  if ((proc_diag2d_copy_out_p != nullptr)) diag2d_copy_out = &(*proc_diag2d_copy_out_p);
  if ((proc_diag3d_copy_out_p != nullptr)) diag3d_copy_out = &(*proc_diag3d_copy_out_p);
  ukca_init();
  if ((ukca_config.l_ukca_mode && (!ukca_config.l_ukca_emissions_off))) {
    glomap_config.l_6bin_dust_no3 = (((((((glomap_config.l_ukca_coarse_no3_prod || glomap_config.l_ukca_fine_no3_prod)) && l_dust) && ((!l_twobin_dust))) && ((!glomap_config.l_ukca_primdu))) && ((!glomap_config.l_no3_prod_in_aero_step))));
    glomap_config.l_2bin_dust_no3 = (((((((glomap_config.l_ukca_coarse_no3_prod || glomap_config.l_ukca_fine_no3_prod)) && l_dust) && l_twobin_dust) && ((!glomap_config.l_ukca_primdu))) && ((!glomap_config.l_no3_prod_in_aero_step))));
    if (glomap_config.l_6bin_dust_no3) {
      glomap_config.i_dust_scheme = 1;
    } else if (glomap_config.l_2bin_dust_no3) {
      glomap_config.i_dust_scheme = 2;
    } else if (glomap_config.l_ukca_primdu) {
      glomap_config.i_dust_scheme = 3;
    } else {
      glomap_config.i_dust_scheme = (-1);
    }
  }
  if ((ukca_config.l_ukca_mode && (glomap_config.i_mode_setup == 11))) {
    throw std::runtime_error("ukca_setup: lines 1764-1774 not ported (not run in the BOMEX reference)");
  }
  ukca_chem1_init();
  asad_mod_pre_setup_init();
  asad_inrats_set_sp_lists();
  if (ukca_config.l_chem_environ_gas_scalars) {
    { const int _e2 = speci.size();
    for (i = 1; i <= _e2; ++i) {
      { const auto _c3 = speci(i);
      if (fstreq(std::string(_c3), std::string("CH4"))) {
        ukca_config.l_chem_environ_ch4_scalar = ((fstreq(std::string(ctype(i)), std::string("CT"))));
      }
      else if (fstreq(std::string(_c3), std::string("CO2"))) {
        ukca_config.l_chem_environ_co2_scalar = ((fstreq(std::string(ctype(i)), std::string("CT"))));
      }
      else if (fstreq(std::string(_c3), std::string("H2"))) {
        ukca_config.l_chem_environ_h2_scalar = ((fstreq(std::string(ctype(i)), std::string("CT"))));
      }
      else if (fstreq(std::string(_c3), std::string("N2"))) {
        ukca_config.l_chem_environ_n2_scalar = ((fstreq(std::string(ctype(i)), std::string("CT"))));
      }
      else if (fstreq(std::string(_c3), std::string("O2"))) {
        ukca_config.l_chem_environ_o2_scalar = ((fstreq(std::string(ctype(i)), std::string("CT"))));
      }
      }
    } }
  }
  init_tracer_req(ukca_config, ptr(advt), (*error_code_ptr), &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) > 0)) {
    return;
  }
  ntp_init();
  ukca_set_config_defs();
  if (((ukca_config.i_ukca_chem != i_ukca_chem_off) && (!ukca_config.l_ukca_emissions_off))) {
    ukca_config.l_diurnal_isopems = (l_ukca_diurnal_isopems && [&]() { for (int _i2 = em_chem_spec.lb(1); _i2 <= em_chem_spec.ub(1); ++_i2) if ((fstreq(std::string(em_chem_spec(_i2)), std::string("C5H8")))) return true; return false; }());
    ukca_config.l_seawater_dms = (((ukca_config.i_ukca_dms_flux != i_dms_flux_off)) && [&]() { for (int _i3 = em_chem_spec.lb(1); _i3 <= em_chem_spec.ub(1); ++_i3) if ((fstreq(std::string(em_chem_spec(_i3)), std::string("DMS")))) return true; return false; }());
  }
  init_diagnostics(error_code_ptr, ukca_config, advt.view(), &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) > 0)) {
    return;
  }
  init_environment_req(ukca_config, glomap_config, speci.view(), advt.view(), lbc_spec.view(), cfc_lumped.view(), em_chem_spec.view(), ctype.view(), (*error_code_ptr), &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) > 0)) {
    return;
  }
  clear_environment_fields();
  l_ukca_config_available = true;
  return;
}

}  // namespace lfric::physics::uk
