// ukca_config_specification_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_config_specification_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// init_ukca_configuration (ukca_config_specification_mod.f90 lines 805-1088)
void init_ukca_configuration() {
  using ukca_missing_data_mod::imdi;
  using ukca_missing_data_mod::rmdi;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::l_ukca_config_available;
  l_ukca_config_available = false;
  ukca_config.row_length = imdi;
  ukca_config.rows = imdi;
  ukca_config.model_levels = imdi;
  ukca_config.bl_levels = imdi;
  ukca_config.nlev_ent_tr_mix = imdi;
  ukca_config.ntype = imdi;
  ukca_config.npft = imdi;
  ukca_config.i_brd_leaf = imdi;
  ukca_config.i_brd_leaf_dec = imdi;
  ukca_config.i_brd_leaf_eg_trop = imdi;
  ukca_config.i_brd_leaf_eg_temp = imdi;
  ukca_config.i_ndl_leaf = imdi;
  ukca_config.i_ndl_leaf_dec = imdi;
  ukca_config.i_ndl_leaf_eg = imdi;
  ukca_config.i_c3_grass = imdi;
  ukca_config.i_c3_crop = imdi;
  ukca_config.i_c3_pasture = imdi;
  ukca_config.i_c4_grass = imdi;
  ukca_config.i_c4_crop = imdi;
  ukca_config.i_c4_pasture = imdi;
  ukca_config.i_shrub = imdi;
  ukca_config.i_shrub_dec = imdi;
  ukca_config.i_shrub_eg = imdi;
  ukca_config.i_urban = imdi;
  ukca_config.i_lake = imdi;
  ukca_config.i_soil = imdi;
  ukca_config.i_ice = imdi;
  if (ukca_config.i_elev_ice.allocated()) ukca_config.i_elev_ice = decltype(ukca_config.i_elev_ice)();
  ukca_config.dzsoil_layer1 = rmdi;
  ukca_config.l_cal360 = false;
  ukca_config.timestep = rmdi;
  ukca_config.i_ukca_chem = imdi;
  ukca_config.l_ukca_chem_aero = false;
  ukca_config.l_ukca_mode = false;
  ukca_config.l_fix_tropopause_level = false;
  ukca_config.fixed_tropopause_level = rmdi;
  ukca_config.l_ukca_ageair = false;
  ukca_config.i_ageair_reset_method = imdi;
  ukca_config.max_ageair_reset_level = imdi;
  ukca_config.max_ageair_reset_height = rmdi;
  ukca_config.l_blankout_invalid_diags = false;
  ukca_config.l_enable_diag_um = false;
  ukca_config.l_ukca_persist_off = false;
  ukca_config.l_timer = false;
  ukca_config.l_ukca_emissions_off = false;
  ukca_config.l_ukca_drydep_off = false;
  ukca_config.l_ukca_wetdep_off = false;
  ukca_config.i_error_method = imdi;
  ukca_config.l_ukca_scale_ppe = false;
  ukca_config.i_ukca_chem_version = imdi;
  ukca_config.nrsteps = imdi;
  ukca_config.chem_timestep = imdi;
  ukca_config.i_chem_timestep_halvings = imdi;
  ukca_config.dts0 = imdi;
  ukca_config.l_ukca_asad_columns = false;
  ukca_config.l_ukca_asad_full = false;
  ukca_config.l_ukca_debug_asad = false;
  ukca_config.l_ukca_intdd = false;
  ukca_config.l_ukca_ddepo3_ocean = false;
  ukca_config.l_ukca_ddep_lev1 = false;
  ukca_config.l_ukca_dry_dep_so2wet = false;
  ukca_config.l_deposition_jules = false;
  ukca_config.nit = imdi;
  ukca_config.l_ukca_quasinewton = false;
  ukca_config.i_ukca_quasinewton_start = imdi;
  ukca_config.i_ukca_quasinewton_end = imdi;
  ukca_config.ukca_chem_seg_size = imdi;
  ukca_config.ukca_chem_full_chunk_size((ukca_config.ukca_chem_full_chunk_size.lb(1) + 0)) = (-1);
  ukca_config.ukca_chem_full_chunk_size((ukca_config.ukca_chem_full_chunk_size.lb(1) + 1)) = (-1);
  ukca_config.ukca_chem_full_chunk_size((ukca_config.ukca_chem_full_chunk_size.lb(1) + 2)) = (-1);
  ukca_config.max_z_for_offline_chem = rmdi;
  ukca_config.nlev_above_trop_o3_env = imdi;
  ukca_config.nlev_ch4_stratloss = imdi;
  ukca_config.l_tracer_lumping = false;
  ukca_config.i_ukca_topboundary = imdi;
  ukca_config.l_ukca_ro2_ntp = false;
  ukca_config.l_ukca_ro2_perm = false;
  ukca_config.l_ukca_intph = false;
  ukca_config.ph_fit_coeff_a = rmdi;
  ukca_config.ph_fit_coeff_b = rmdi;
  ukca_config.ph_fit_intercept = rmdi;
  ukca_config.l_ukca_scale_soa_yield_mt = false;
  ukca_config.soa_yield_scaling_mt = rmdi;
  ukca_config.l_ukca_scale_soa_yield_isop = false;
  ukca_config.soa_yield_scaling_isop = rmdi;
  ukca_config.dry_depvel_so2_scaling = rmdi;
  ukca_config.l_ukca_het_psc = false;
  ukca_config.i_ukca_hetconfig = imdi;
  ukca_config.l_ukca_limit_nat = false;
  ukca_config.l_ukca_sa_clim = false;
  ukca_config.l_ukca_trophet = false;
  ukca_config.l_ukca_classic_hetchem = false;
  ukca_config.l_use_photolysis = false;
  ukca_config.l_ukca_ibvoc = false;
  ukca_config.l_ukca_inferno = false;
  ukca_config.l_ukca_inferno_ch4 = false;
  ukca_config.i_inferno_emi = imdi;
  ukca_config.l_ukca_so2ems_expvolc = false;
  ukca_config.l_ukca_so2ems_plumeria = false;
  ukca_config.l_ukca_qch4inter = false;
  ukca_config.mode_parfrac = rmdi;
  ukca_config.l_ukca_enable_seadms_ems = false;
  ukca_config.l_ukca_emsdrvn_ch4 = false;
  ukca_config.i_ukca_dms_flux = imdi;
  ukca_config.l_ukca_scale_seadms_ems = false;
  ukca_config.seadms_ems_scaling = rmdi;
  ukca_config.l_ukca_linox_scaling = false;
  ukca_config.lightnox_scale_fac = rmdi;
  ukca_config.i_ukca_light_param = imdi;
  ukca_config.l_support_ems_vertprof = false;
  ukca_config.l_support_ems_gridbox_units = false;
  ukca_config.l_suppress_ems = false;
  ukca_config.anth_so2_ems_scaling = rmdi;
  ukca_config.l_ukca_h2o_feedback = false;
  ukca_config.l_ukca_conserve_h = false;
  ukca_config.l_param_conv = false;
  ukca_config.l_ctile = false;
  ukca_config.l_zon_av_ozone = false;
  ukca_config.i_strat_lbc_source = imdi;
  ukca_config.l_chem_environ_gas_scalars = false;
  ukca_config.l_chem_environ_co2_fld = false;
  ukca_config.l_ukca_prescribech4 = false;
  ukca_config.l_use_classic_so4 = false;
  ukca_config.l_use_classic_soot = false;
  ukca_config.l_use_classic_ocff = false;
  ukca_config.l_use_classic_biogenic = false;
  ukca_config.l_use_classic_seasalt = false;
  ukca_config.l_use_gridbox_volume = false;
  ukca_config.l_use_gridbox_mass = false;
  ukca_config.l_environ_rel_humid = false;
  ukca_config.l_environ_z_top = false;
  ukca_config.env_log_step = imdi;
  ukca_config.l_fix_ukca_cloud_frac = false;
  ukca_config.l_fix_improve_drydep = false;
  ukca_config.l_fix_ukca_h2dd_x = false;
  ukca_config.l_fix_drydep_so2_water = false;
  ukca_config.l_fix_ukca_offox_h2o_fac = false;
  ukca_config.l_fix_ukca_h2so4_ystore = false;
  ukca_config.l_fix_ukca_n2o5_h2o = false;
  ukca_config.i_photol_scheme = imdi;
  ukca_config.i_photol_scheme_off = imdi;
  ukca_config.i_photol_scheme_strat_only = imdi;
  ukca_config.i_photol_scheme_2d = imdi;
  ukca_config.i_photol_scheme_fastjx = imdi;
  ukca_config.l_ukca_chem = false;
  ukca_config.l_ukca_trop = false;
  ukca_config.l_ukca_aerchem = false;
  ukca_config.l_ukca_raq = false;
  ukca_config.l_ukca_raqaero = false;
  ukca_config.l_ukca_offline_be = false;
  ukca_config.l_ukca_tropisop = false;
  ukca_config.l_ukca_strattrop = false;
  ukca_config.l_ukca_strat = false;
  ukca_config.l_ukca_offline = false;
  ukca_config.l_ukca_cristrat = false;
  ukca_config.l_ukca_stratcfc = false;
  ukca_config.l_ukca_achem = false;
  ukca_config.l_ukca_nr_aqchem = false;
  ukca_config.l_ukca_advh2o = false;
  ukca_config.l_asad_chem_diags_support = false;
  ukca_config.l_diurnal_isopems = false;
  ukca_config.l_seawater_dms = false;
  ukca_config.l_chem_environ_ch4_scalar = false;
  ukca_config.l_chem_environ_co2_scalar = false;
  ukca_config.l_chem_environ_h2_scalar = false;
  ukca_config.l_chem_environ_n2_scalar = false;
  ukca_config.l_chem_environ_o2_scalar = false;
  ukca_config.ukca_int_method = imdi;
  ukca_config.timesteps_per_day = imdi;
  ukca_config.timesteps_per_hour = imdi;
  glomap_config.i_mode_nzts = imdi;
  glomap_config.ukca_mode_seg_size = imdi;
  glomap_config.i_mode_setup = imdi;
  glomap_config.l_mode_bhn_on = false;
  glomap_config.l_mode_bln_on = false;
  glomap_config.i_mode_bln_param_method = imdi;
  glomap_config.mode_activation_dryr = rmdi;
  glomap_config.l_dust_mp_ageing = false;
  glomap_config.dry_depvel_acc_scaling = rmdi;
  glomap_config.acc_cor_scav_scaling = rmdi;
  for (int _i2 = glomap_config.solinsol_hygro_ratio.lb(1); _i2 <= glomap_config.solinsol_hygro_ratio.ub(1); ++_i2)
    glomap_config.solinsol_hygro_ratio(_i2) = rmdi;
  glomap_config.l_ddepaer = false;
  glomap_config.mode_incld_so2_rfrac = rmdi;
  glomap_config.l_aero_rainout = false;
  glomap_config.l_cv_rainout = false;
  glomap_config.i_mode_nucscav = imdi;
  glomap_config.l_impc_scav = false;
  glomap_config.l_dust_mp_slinn_impc_scav = false;
  glomap_config.l_ukca_primss = false;
  glomap_config.l_ukca_primsu = false;
  glomap_config.l_ukca_primdu = false;
  glomap_config.l_ukca_primbcoc = false;
  glomap_config.l_ukca_prim_moc = false;
  glomap_config.l_bcoc_bf = false;
  glomap_config.l_bcoc_bm = false;
  glomap_config.l_bcoc_ff = false;
  glomap_config.l_ukca_scale_biom_aer_ems = false;
  glomap_config.biom_aer_ems_scaling = rmdi;
  glomap_config.l_ukca_fine_no3_prod = false;
  glomap_config.l_ukca_coarse_no3_prod = false;
  glomap_config.l_no3_prod_in_aero_step = false;
  glomap_config.hno3_uptake_coeff = rmdi;
  glomap_config.l_ukca_scale_sea_salt_ems = false;
  glomap_config.sea_salt_ems_scaling = rmdi;
  glomap_config.l_ukca_scale_marine_pom_ems = false;
  glomap_config.marine_pom_ems_scaling = rmdi;
  glomap_config.i_primss_method = imdi;
  glomap_config.l_ukca_mp_fragment = false;
  glomap_config.l_ukca_mp_fibre = false;
  glomap_config.l_ukca_radaer = false;
  glomap_config.i_ukca_tune_bc = imdi;
  glomap_config.i_ukca_activation_scheme = imdi;
  glomap_config.i_ukca_nwbins = imdi;
  glomap_config.sigwmin = rmdi;
  glomap_config.l_ntpreq_n_activ_sum = false;
  glomap_config.l_ntpreq_dryd_nuc_sol = false;
  glomap_config.l_ukca_sfix = false;
  glomap_config.sigma_updraught_scaling = rmdi;
  glomap_config.l_fix_neg_pvol_wat = false;
  glomap_config.l_fix_ukca_impscav = false;
  glomap_config.l_fix_nacl_density = false;
  glomap_config.l_improve_aero_drydep = false;
  glomap_config.l_fix_ukca_water_content = false;
  glomap_config.l_fix_ukca_activate_pdf = false;
  glomap_config.l_fix_ukca_activate_vert_rep = false;
  glomap_config.l_bug_repro_tke_index = false;
  glomap_config.l_fix_ukca_hygroscopicities = false;
  glomap_config.n_dust_emissions = imdi;
  glomap_config.i_dust_scheme = imdi;
  glomap_config.l_6bin_dust_no3 = false;
  glomap_config.l_2bin_dust_no3 = false;
  return;
}

// copy_config_vector_integer (ukca_config_specification_mod.f90 lines 1872-1895)
void copy_config_vector_integer(A1<int>& vec_in, A1<int>& vec_out) {
  throw std::runtime_error("copy_config_vector_integer: lines 1884-1894 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
