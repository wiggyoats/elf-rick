// ukca_environment_req_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_environment_req_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/atm_fields_bounds_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/modules/ukca_fieldname_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_environment_req_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"

namespace lfric::physics::uk {

// init_environment_req (ukca_environment_req_mod.f90 lines 365-1771)
void init_environment_req(ukca_config_spec_type& ukca_config, glomap_config_spec_type& glomap_config, V1<std::string> speci_v, V1<std::string> advt_v, V1<std::string> lbc_spec_v, V1<std::string> cfc_lumped_v, V1<std::string> em_chem_spec_v, V1<std::string> ctype_v, int& error_code, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_specification_mod::i_light_param_pr;
  using ukca_config_specification_mod::i_light_param_luhar;
  using ukca_config_specification_mod::i_strat_lbc_env;
  using ukca_config_specification_mod::i_strat_lbc_off;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::i_light_param_ext;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::i_top_bc;
  using ukca_config_specification_mod::i_primss_method_jaegle;
  using atm_fields_bounds_mod::tdims;
  using ukca_missing_data_mod::imdi;
  using ukca_fieldname_mod::fldname_sin_declination;
  using ukca_fieldname_mod::fldname_equation_of_time;
  using ukca_fieldname_mod::fldname_soil_moisture_layer1;
  using ukca_fieldname_mod::fldname_fland;
  using ukca_fieldname_mod::fldname_latitude;
  using ukca_fieldname_mod::fldname_longitude;
  using ukca_fieldname_mod::fldname_sin_latitude;
  using ukca_fieldname_mod::fldname_cos_latitude;
  using ukca_fieldname_mod::fldname_tan_latitude;
  using ukca_fieldname_mod::fldname_conv_cloud_lwp;
  using ukca_fieldname_mod::fldname_tstar;
  using ukca_fieldname_mod::fldname_zbl;
  using ukca_fieldname_mod::fldname_rough_length;
  using ukca_fieldname_mod::fldname_seaice_frac;
  using ukca_fieldname_mod::fldname_frac_types;
  using ukca_fieldname_mod::fldname_laift_lp;
  using ukca_fieldname_mod::fldname_canhtft_lp;
  using ukca_fieldname_mod::fldname_tstar_tile;
  using ukca_fieldname_mod::fldname_z0tile_lp;
  using ukca_fieldname_mod::fldname_pstar;
  using ukca_fieldname_mod::fldname_surf_albedo;
  using ukca_fieldname_mod::fldname_zhsc;
  using ukca_fieldname_mod::fldname_u_scalar_10m;
  using ukca_fieldname_mod::fldname_surf_hf;
  using ukca_fieldname_mod::fldname_u_s;
  using ukca_fieldname_mod::fldname_dms_sea_conc;
  using ukca_fieldname_mod::fldname_chloro_sea;
  using ukca_fieldname_mod::fldname_dust_flux_div1;
  using ukca_fieldname_mod::fldname_dust_flux_div2;
  using ukca_fieldname_mod::fldname_dust_flux_div3;
  using ukca_fieldname_mod::fldname_dust_flux_div4;
  using ukca_fieldname_mod::fldname_dust_flux_div5;
  using ukca_fieldname_mod::fldname_dust_flux_div6;
  using ukca_fieldname_mod::fldname_surf_wetness;
  using ukca_fieldname_mod::fldname_kent;
  using ukca_fieldname_mod::fldname_kent_dsc;
  using ukca_fieldname_mod::fldname_conv_cloud_base;
  using ukca_fieldname_mod::fldname_conv_cloud_top;
  using ukca_fieldname_mod::fldname_land_sea_mask;
  using ukca_fieldname_mod::fldname_l_tile_active;
  using ukca_fieldname_mod::fldname_theta;
  using ukca_fieldname_mod::fldname_q;
  using ukca_fieldname_mod::fldname_qcf;
  using ukca_fieldname_mod::fldname_conv_cloud_amount;
  using ukca_fieldname_mod::fldname_rho_r2;
  using ukca_fieldname_mod::fldname_qcl;
  using ukca_fieldname_mod::fldname_exner_rho_levels;
  using ukca_fieldname_mod::fldname_area_cloud_fraction;
  using ukca_fieldname_mod::fldname_cloud_frac;
  using ukca_fieldname_mod::fldname_cloud_liq_frac;
  using ukca_fieldname_mod::fldname_exner_theta_levels;
  using ukca_fieldname_mod::fldname_p_rho_levels;
  using ukca_fieldname_mod::fldname_p_theta_levels;
  using ukca_fieldname_mod::fldname_rhokh_rdz;
  using ukca_fieldname_mod::fldname_dtrdz;
  using ukca_fieldname_mod::fldname_we_lim;
  using ukca_fieldname_mod::fldname_t_frac;
  using ukca_fieldname_mod::fldname_zrzi;
  using ukca_fieldname_mod::fldname_we_lim_dsc;
  using ukca_fieldname_mod::fldname_t_frac_dsc;
  using ukca_fieldname_mod::fldname_zrzi_dsc;
  using ukca_fieldname_mod::fldname_stcon;
  using ukca_fieldname_mod::fldname_ls_rain3d;
  using ukca_fieldname_mod::fldname_ls_snow3d;
  using ukca_fieldname_mod::fldname_autoconv;
  using ukca_fieldname_mod::fldname_accretion;
  using ukca_fieldname_mod::fldname_conv_rain3d;
  using ukca_fieldname_mod::fldname_conv_snow3d;
  using ukca_fieldname_mod::fldname_rim_cry;
  using ukca_fieldname_mod::fldname_rim_agg;
  using ukca_fieldname_mod::fldname_vertvel;
  using ukca_fieldname_mod::fldname_bl_tke;
  using ukca_fieldname_mod::fldname_h2o2_offline;
  using ukca_fieldname_mod::fldname_ho2_offline;
  using ukca_fieldname_mod::fldname_no3_offline;
  using ukca_fieldname_mod::fldname_o3_offline;
  using ukca_fieldname_mod::fldname_oh_offline;
  using ukca_fieldname_mod::fldname_interf_z;
  using ukca_fieldname_mod::fldname_ibvoc_terpene;
  using ukca_fieldname_mod::fldname_inferno_bc;
  using ukca_fieldname_mod::fldname_inferno_oc;
  using ukca_fieldname_mod::fldname_inferno_so2;
  using ukca_fieldname_mod::fldname_inferno_dms;
  using ukca_fieldname_mod::fldname_rel_humid_frac;
  using ukca_fieldname_mod::fldname_rel_humid_frac_clr;
  using ukca_fieldname_mod::fldname_qsvp;
  using ukca_environment_fields_mod::environ_field_info;
  using ukca_environment_fields_mod::environ_field_ptrs;
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_fields_mod::no_bound_value;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_environment_req_mod::group_scalar_real;
  using ukca_environment_req_mod::group_flat_integer;
  using ukca_environment_req_mod::group_flat_real;
  using ukca_environment_req_mod::group_flat_logical;
  using ukca_environment_req_mod::group_flatpft_real;
  using ukca_environment_req_mod::group_fullht_real;
  using ukca_environment_req_mod::group_fullht0_real;
  using ukca_environment_req_mod::group_fullhtp1_real;
  using ukca_environment_req_mod::group_bllev_real;
  using ukca_environment_req_mod::group_entlev_real;
  using ukca_environment_req_mod::group_land_real;
  using ukca_environment_req_mod::group_landtile_real;
  using ukca_environment_req_mod::group_landtile_logical;
  using ukca_environment_req_mod::group_landpft_real;
  using ukca_environment_req_mod::environ_field_varnames;
  V1<std::string> speci = rebase(speci_v, 1);
  V1<std::string> advt = rebase(advt_v, 1);
  V1<std::string> lbc_spec = rebase(lbc_spec_v, 1);
  V1<std::string> cfc_lumped = rebase(cfc_lumped_v, 1);
  V1<std::string> em_chem_spec = rebase(em_chem_spec_v, 1);
  V1<std::string> ctype = rebase(ctype_v, 1);
  const int n_max = 151;
  const std::string routinename = "INIT_ENVIRONMENT_REQ";
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  static A1<std::string> fld_names(1, n_max, std::string(""));
  [[maybe_unused]] A1<env_field_info_type> fld_info(1, n_max);
  using ukca_chem_defs_mod::ratj_defs;
  using ukca_fieldname_mod::fldname_atmospheric_ch4;
  using ukca_fieldname_mod::fldname_atmospheric_co2;
  using ukca_fieldname_mod::fldname_atmospheric_h2;
  using ukca_fieldname_mod::fldname_atmospheric_n2;
  using ukca_fieldname_mod::fldname_atmospheric_o2;
  using ukca_fieldname_mod::fldname_atmospheric_n2o;
  using ukca_fieldname_mod::fldname_atmospheric_cfc11;
  using ukca_fieldname_mod::fldname_atmospheric_cfc12;
  using ukca_fieldname_mod::fldname_atmospheric_cfc113;
  using ukca_fieldname_mod::fldname_atmospheric_hcfc22;
  using ukca_fieldname_mod::fldname_atmospheric_mebr;
  using ukca_fieldname_mod::fldname_atmospheric_mecl;
  using ukca_fieldname_mod::fldname_atmospheric_cfc114;
  using ukca_fieldname_mod::fldname_atmospheric_cfc115;
  using ukca_fieldname_mod::fldname_atmospheric_ccl4;
  using ukca_fieldname_mod::fldname_atmospheric_meccl3;
  using ukca_fieldname_mod::fldname_atmospheric_hcfc141b;
  using ukca_fieldname_mod::fldname_atmospheric_hcfc142b;
  using ukca_fieldname_mod::fldname_atmospheric_h1211;
  using ukca_fieldname_mod::fldname_atmospheric_h1202;
  using ukca_fieldname_mod::fldname_atmospheric_h1301;
  using ukca_fieldname_mod::fldname_atmospheric_h2402;
  using ukca_fieldname_mod::fldname_atmospheric_cos;
  using ukca_fieldname_mod::fldname_grid_surf_area;
  using ukca_fieldname_mod::fldname_photol_rates;
  using ukca_fieldname_mod::fldname_ibvoc_isoprene;
  using ukca_fieldname_mod::fldname_ibvoc_methanol;
  using ukca_fieldname_mod::fldname_ibvoc_acetone;
  using ukca_fieldname_mod::fldname_inferno_ch4;
  using ukca_fieldname_mod::fldname_inferno_co;
  using ukca_fieldname_mod::fldname_inferno_nox;
  using ukca_fieldname_mod::fldname_inferno_c2h6;
  using ukca_fieldname_mod::fldname_inferno_c3h8;
  using ukca_fieldname_mod::fldname_inferno_hcho;
  using ukca_fieldname_mod::fldname_inferno_mecho;
  using ukca_fieldname_mod::fldname_inferno_nh3;
  using ukca_fieldname_mod::fldname_grid_volume;
  using ukca_fieldname_mod::fldname_grid_airmass;
  using ukca_environment_req_mod::group_fullhtphot_real;
  env_field_info_type fld_info_default;
  [[maybe_unused]] lg l_solang = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_req_strat_lbc = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_req_emiss = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  std::string use_fldname;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (l_environ_req_available) clear_environment_req();
  if ((((!ukca_config.l_ukca_chem)) && ((!ukca_config.l_ukca_mode)))) {
    throw std::runtime_error("init_environment_req: lines 471-477 not ported (not run in the BOMEX reference)");
  }
  fld_info_default.group = group_fullht_real;
  fld_info_default.lbound_dim1 = 1;
  fld_info_default.ubound_dim1 = ukca_config.row_length;
  fld_info_default.lbound_dim2 = 1;
  fld_info_default.ubound_dim2 = ukca_config.rows;
  fld_info_default.lbound_dim3 = 1;
  fld_info_default.ubound_dim3 = ukca_config.model_levels;
  fld_info_default.lbound_dim4 = 1;
  fld_info_default.ubound_dim4 = 1;
  fld_info_default.l_land_only = false;
  for (int _i1 = 1; _i1 <= n_max; ++_i1)
    fld_info(_i1) = fld_info_default;
  l_solang = ((((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be) || ((ukca_config.l_diurnal_isopems && (!ukca_config.l_ukca_emissions_off)))) || (ukca_config.i_photol_scheme == ukca_config.i_photol_scheme_fastjx)) || (ukca_config.i_photol_scheme == ukca_config.i_photol_scheme_strat_only));
  n = 0;
  if (l_solang) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_sin_declination;
      fld_info(n).group = group_scalar_real;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_equation_of_time;
      fld_info(n).group = group_scalar_real;
    }
  }
  l_req_strat_lbc = ((ukca_config.i_strat_lbc_source == i_strat_lbc_env));
  if (((((l_req_strat_lbc && [&]() { for (int _i2 = lbc_spec.lb(1); _i2 <= lbc_spec.ub(1); ++_i2) if ((fstreq(std::string(lbc_spec(_i2)), std::string("CH4       ")))) return true; return false; }())) || ukca_config.l_chem_environ_ch4_scalar) || ((ukca_config.l_ukca_prescribech4 && [&]() { for (int _i3 = advt.lb(1); _i3 <= advt.ub(1); ++_i3) if ((fstreq(std::string(advt(_i3)), std::string("CH4       ")))) return true; return false; }())))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_atmospheric_ch4;
      fld_info(n).group = group_scalar_real;
    }
  }
  if ((((l_req_strat_lbc && [&]() { for (int _i4 = lbc_spec.lb(1); _i4 <= lbc_spec.ub(1); ++_i4) if ((fstreq(std::string(lbc_spec(_i4)), std::string("CO2       ")))) return true; return false; }())) || ukca_config.l_chem_environ_co2_scalar)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_atmospheric_co2;
      fld_info(n).group = group_scalar_real;
    }
  }
  if ((((l_req_strat_lbc && [&]() { for (int _i5 = lbc_spec.lb(1); _i5 <= lbc_spec.ub(1); ++_i5) if ((fstreq(std::string(lbc_spec(_i5)), std::string("H2        ")))) return true; return false; }())) || ukca_config.l_chem_environ_h2_scalar)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_atmospheric_h2;
      fld_info(n).group = group_scalar_real;
    }
  }
  if ((((l_req_strat_lbc && [&]() { for (int _i6 = lbc_spec.lb(1); _i6 <= lbc_spec.ub(1); ++_i6) if ((fstreq(std::string(lbc_spec(_i6)), std::string("N2        ")))) return true; return false; }())) || ukca_config.l_chem_environ_n2_scalar)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_atmospheric_n2;
      fld_info(n).group = group_scalar_real;
    }
  }
  if ((((l_req_strat_lbc && [&]() { for (int _i7 = lbc_spec.lb(1); _i7 <= lbc_spec.ub(1); ++_i7) if ((fstreq(std::string(lbc_spec(_i7)), std::string("O2        ")))) return true; return false; }())) || ukca_config.l_chem_environ_o2_scalar)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_atmospheric_o2;
      fld_info(n).group = group_scalar_real;
    }
  }
  if (l_req_strat_lbc) {
    if ([&]() { for (int _i8 = lbc_spec.lb(1); _i8 <= lbc_spec.ub(1); ++_i8) if ((fstreq(std::string(lbc_spec(_i8)), std::string("N2O       ")))) return true; return false; }()) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_n2o;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i9 = lbc_spec.lb(1); _i9 <= lbc_spec.ub(1); ++_i9) if ((fstreq(std::string(lbc_spec(_i9)), std::string("CFCl3     ")))) return true; return false; }() || [&]() { for (int _i10 = cfc_lumped.lb(1); _i10 <= cfc_lumped.ub(1); ++_i10) if ((fstreq(std::string(cfc_lumped(_i10)), std::string("CFCl3     ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_cfc11;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i11 = lbc_spec.lb(1); _i11 <= lbc_spec.ub(1); ++_i11) if ((fstreq(std::string(lbc_spec(_i11)), std::string("CF2Cl2    ")))) return true; return false; }() || [&]() { for (int _i12 = cfc_lumped.lb(1); _i12 <= cfc_lumped.ub(1); ++_i12) if ((fstreq(std::string(cfc_lumped(_i12)), std::string("CF2Cl2    ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_cfc12;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i13 = lbc_spec.lb(1); _i13 <= lbc_spec.ub(1); ++_i13) if ((fstreq(std::string(lbc_spec(_i13)), std::string("CF2ClCFCl2")))) return true; return false; }() || [&]() { for (int _i14 = cfc_lumped.lb(1); _i14 <= cfc_lumped.ub(1); ++_i14) if ((fstreq(std::string(cfc_lumped(_i14)), std::string("CF2ClCFCl2")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_cfc113;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i15 = lbc_spec.lb(1); _i15 <= lbc_spec.ub(1); ++_i15) if ((fstreq(std::string(lbc_spec(_i15)), std::string("CHF2Cl    ")))) return true; return false; }() || [&]() { for (int _i16 = cfc_lumped.lb(1); _i16 <= cfc_lumped.ub(1); ++_i16) if ((fstreq(std::string(cfc_lumped(_i16)), std::string("CHF2Cl    ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_hcfc22;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i17 = lbc_spec.lb(1); _i17 <= lbc_spec.ub(1); ++_i17) if ((fstreq(std::string(lbc_spec(_i17)), std::string("CF3CHF2   ")))) return true; return false; }() || [&]() { for (int _i18 = cfc_lumped.lb(1); _i18 <= cfc_lumped.ub(1); ++_i18) if ((fstreq(std::string(cfc_lumped(_i18)), std::string("CF3CHF2   ")))) return true; return false; }())) {
      throw std::runtime_error("init_environment_req: lines 635-639 not ported (not run in the BOMEX reference)");
    }
    if (([&]() { for (int _i19 = lbc_spec.lb(1); _i19 <= lbc_spec.ub(1); ++_i19) if ((fstreq(std::string(lbc_spec(_i19)), std::string("CHF2FCF3  ")))) return true; return false; }() || [&]() { for (int _i20 = cfc_lumped.lb(1); _i20 <= cfc_lumped.ub(1); ++_i20) if ((fstreq(std::string(cfc_lumped(_i20)), std::string("CHF2FCF3  ")))) return true; return false; }())) {
      throw std::runtime_error("init_environment_req: lines 642-646 not ported (not run in the BOMEX reference)");
    }
    if (([&]() { for (int _i21 = lbc_spec.lb(1); _i21 <= lbc_spec.ub(1); ++_i21) if ((fstreq(std::string(lbc_spec(_i21)), std::string("MeBr      ")))) return true; return false; }() || [&]() { for (int _i22 = cfc_lumped.lb(1); _i22 <= cfc_lumped.ub(1); ++_i22) if ((fstreq(std::string(cfc_lumped(_i22)), std::string("MeBr      ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_mebr;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i23 = lbc_spec.lb(1); _i23 <= lbc_spec.ub(1); ++_i23) if ((fstreq(std::string(lbc_spec(_i23)), std::string("CF2Cl2    ")))) return true; return false; }() || [&]() { for (int _i24 = cfc_lumped.lb(1); _i24 <= cfc_lumped.ub(1); ++_i24) if ((fstreq(std::string(cfc_lumped(_i24)), std::string("CF2Cl2    ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_mecl;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i25 = lbc_spec.lb(1); _i25 <= lbc_spec.ub(1); ++_i25) if ((fstreq(std::string(lbc_spec(_i25)), std::string("CH2Br2    ")))) return true; return false; }() || [&]() { for (int _i26 = cfc_lumped.lb(1); _i26 <= cfc_lumped.ub(1); ++_i26) if ((fstreq(std::string(cfc_lumped(_i26)), std::string("CH2Br2    ")))) return true; return false; }())) {
      throw std::runtime_error("init_environment_req: lines 663-667 not ported (not run in the BOMEX reference)");
    }
    if (([&]() { for (int _i27 = lbc_spec.lb(1); _i27 <= lbc_spec.ub(1); ++_i27) if ((fstreq(std::string(lbc_spec(_i27)), std::string("CHBr3     ")))) return true; return false; }() || [&]() { for (int _i28 = cfc_lumped.lb(1); _i28 <= cfc_lumped.ub(1); ++_i28) if ((fstreq(std::string(cfc_lumped(_i28)), std::string("CHBr3     ")))) return true; return false; }())) {
      throw std::runtime_error("init_environment_req: lines 670-674 not ported (not run in the BOMEX reference)");
    }
    if (([&]() { for (int _i29 = lbc_spec.lb(1); _i29 <= lbc_spec.ub(1); ++_i29) if ((fstreq(std::string(lbc_spec(_i29)), std::string("CF2ClCF2Cl")))) return true; return false; }() || [&]() { for (int _i30 = cfc_lumped.lb(1); _i30 <= cfc_lumped.ub(1); ++_i30) if ((fstreq(std::string(cfc_lumped(_i30)), std::string("CF2ClCF2Cl")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_cfc114;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i31 = lbc_spec.lb(1); _i31 <= lbc_spec.ub(1); ++_i31) if ((fstreq(std::string(lbc_spec(_i31)), std::string("CF2ClCF3  ")))) return true; return false; }() || [&]() { for (int _i32 = cfc_lumped.lb(1); _i32 <= cfc_lumped.ub(1); ++_i32) if ((fstreq(std::string(cfc_lumped(_i32)), std::string("CF2ClCF3  ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_cfc115;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i33 = lbc_spec.lb(1); _i33 <= lbc_spec.ub(1); ++_i33) if ((fstreq(std::string(lbc_spec(_i33)), std::string("CCl4      ")))) return true; return false; }() || [&]() { for (int _i34 = cfc_lumped.lb(1); _i34 <= cfc_lumped.ub(1); ++_i34) if ((fstreq(std::string(cfc_lumped(_i34)), std::string("CCl4      ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_ccl4;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i35 = lbc_spec.lb(1); _i35 <= lbc_spec.ub(1); ++_i35) if ((fstreq(std::string(lbc_spec(_i35)), std::string("MeCCl3    ")))) return true; return false; }() || [&]() { for (int _i36 = cfc_lumped.lb(1); _i36 <= cfc_lumped.ub(1); ++_i36) if ((fstreq(std::string(cfc_lumped(_i36)), std::string("MeCCl3    ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_meccl3;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i37 = lbc_spec.lb(1); _i37 <= lbc_spec.ub(1); ++_i37) if ((fstreq(std::string(lbc_spec(_i37)), std::string("MeCFCl2   ")))) return true; return false; }() || [&]() { for (int _i38 = cfc_lumped.lb(1); _i38 <= cfc_lumped.ub(1); ++_i38) if ((fstreq(std::string(cfc_lumped(_i38)), std::string("MeCFCl2   ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_hcfc141b;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i39 = lbc_spec.lb(1); _i39 <= lbc_spec.ub(1); ++_i39) if ((fstreq(std::string(lbc_spec(_i39)), std::string("MeCF2Cl   ")))) return true; return false; }() || [&]() { for (int _i40 = cfc_lumped.lb(1); _i40 <= cfc_lumped.ub(1); ++_i40) if ((fstreq(std::string(cfc_lumped(_i40)), std::string("MeCF2Cl   ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_hcfc142b;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i41 = lbc_spec.lb(1); _i41 <= lbc_spec.ub(1); ++_i41) if ((fstreq(std::string(lbc_spec(_i41)), std::string("CF2ClBr   ")))) return true; return false; }() || [&]() { for (int _i42 = cfc_lumped.lb(1); _i42 <= cfc_lumped.ub(1); ++_i42) if ((fstreq(std::string(cfc_lumped(_i42)), std::string("CF2ClBr   ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_h1211;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i43 = lbc_spec.lb(1); _i43 <= lbc_spec.ub(1); ++_i43) if ((fstreq(std::string(lbc_spec(_i43)), std::string("CF2Br2    ")))) return true; return false; }() || [&]() { for (int _i44 = cfc_lumped.lb(1); _i44 <= cfc_lumped.ub(1); ++_i44) if ((fstreq(std::string(cfc_lumped(_i44)), std::string("CF2Br2    ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_h1202;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i45 = lbc_spec.lb(1); _i45 <= lbc_spec.ub(1); ++_i45) if ((fstreq(std::string(lbc_spec(_i45)), std::string("CF3Br     ")))) return true; return false; }() || [&]() { for (int _i46 = cfc_lumped.lb(1); _i46 <= cfc_lumped.ub(1); ++_i46) if ((fstreq(std::string(cfc_lumped(_i46)), std::string("CF3Br     ")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_h1301;
        fld_info(n).group = group_scalar_real;
      }
    }
    if (([&]() { for (int _i47 = lbc_spec.lb(1); _i47 <= lbc_spec.ub(1); ++_i47) if ((fstreq(std::string(lbc_spec(_i47)), std::string("CF2BrCF2Br")))) return true; return false; }() || [&]() { for (int _i48 = cfc_lumped.lb(1); _i48 <= cfc_lumped.ub(1); ++_i48) if ((fstreq(std::string(cfc_lumped(_i48)), std::string("CF2BrCF2Br")))) return true; return false; }())) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_h2402;
        fld_info(n).group = group_scalar_real;
      }
    }
    if ([&]() { for (int _i49 = lbc_spec.lb(1); _i49 <= lbc_spec.ub(1); ++_i49) if ((fstreq(std::string(lbc_spec(_i49)), std::string("COS       ")))) return true; return false; }()) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_atmospheric_cos;
        fld_info(n).group = group_scalar_real;
      }
    }
  }
  if ((!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems)))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_kent;
      fld_info(n).group = group_flat_integer;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_kent_dsc;
      fld_info(n).group = group_flat_integer;
    }
  }
  if ((((ukca_config.i_ukca_light_param == i_light_param_pr) || (ukca_config.i_ukca_light_param == i_light_param_luhar)) || (ukca_config.i_photol_scheme == ukca_config.i_photol_scheme_fastjx))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_conv_cloud_base;
      fld_info(n).group = group_flat_integer;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_conv_cloud_top;
      fld_info(n).group = group_flat_integer;
    }
  }
  if (glomap_config.l_improve_aero_drydep) {
    throw std::runtime_error("init_environment_req: lines 796-800 not ported (not run in the BOMEX reference)");
  }
  n = (n + 1);
  if ((n <= n_max)) {
    fld_names(n) = fldname_pstar;
    fld_info(n).group = group_flat_real;
  }
  if (((ukca_config.i_ukca_topboundary >= i_top_bc) || (!((((ukca_config.l_fix_tropopause_level && ukca_config.l_ukca_drydep_off) && ukca_config.l_ukca_wetdep_off) && (((ukca_config.l_ukca_emissions_off || (ukca_config.i_ukca_light_param == i_light_param_off)) || (ukca_config.i_ukca_light_param == i_light_param_ext)))))))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_latitude;
      fld_info(n).group = group_flat_real;
    }
  }
  if (((((!ukca_config.l_ukca_emissions_off)) || l_solang) || (!((ukca_config.l_ukca_intdd || ukca_config.l_ukca_drydep_off))))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_longitude;
      fld_info(n).group = group_flat_real;
    }
  }
  if (l_solang) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_cos_latitude;
      fld_info(n).group = group_flat_real;
    }
  }
  if ((l_solang || ukca_config.l_ukca_intdd)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_sin_latitude;
      fld_info(n).group = group_flat_real;
    }
  }
  if ((l_solang || (!((ukca_config.l_ukca_intdd || ukca_config.l_ukca_drydep_off))))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_tan_latitude;
      fld_info(n).group = group_flat_real;
    }
  }
  if (((ukca_config.l_ukca_intdd || glomap_config.l_mode_bln_on) || (!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems))))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_zbl;
      fld_info(n).group = group_flat_real;
    }
  }
  if (((((!ukca_config.l_ukca_drydep_off)) || ukca_config.l_seawater_dms) || ((glomap_config.i_primss_method == i_primss_method_jaegle)))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_tstar;
      fld_info(n).group = group_flat_real;
    }
  }
  if ((((ukca_config.l_ukca_intdd || ((glomap_config.l_ddepaer && (!glomap_config.l_improve_aero_drydep)))) || ukca_config.l_seawater_dms) || glomap_config.l_ukca_primss)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_seaice_frac;
      fld_info(n).group = group_flat_real;
    }
  }
  if ((!ukca_config.l_ukca_drydep_off)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_rough_length;
      fld_info(n).group = group_flat_real;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_u_s;
      fld_info(n).group = group_flat_real;
    }
    if (ukca_config.l_ukca_intdd) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_surf_hf;
        fld_info(n).group = group_flat_real;
      }
      if (ukca_config.l_ukca_dry_dep_so2wet) {
        n = (n + 1);
        if ((n <= n_max)) {
          fld_names(n) = fldname_surf_wetness;
          fld_info(n).group = group_flat_real;
        }
      }
    }
  }
  if ((ukca_config.i_photol_scheme == ukca_config.i_photol_scheme_fastjx)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_conv_cloud_lwp;
      fld_info(n).group = group_flat_real;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_surf_albedo;
      fld_info(n).group = group_flat_real;
    }
  }
  if ((!ukca_config.l_ukca_emissions_off)) {
    if ((!ukca_config.l_suppress_ems)) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_zhsc;
        fld_info(n).group = group_flat_real;
      }
    }
    if ((ukca_config.l_seawater_dms || glomap_config.l_ukca_primss)) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_u_scalar_10m;
        fld_info(n).group = group_flat_real;
      }
    }
    if (((((ukca_config.i_ukca_light_param != i_light_param_off) || (((ukca_config.i_strat_lbc_source != imdi) && (ukca_config.i_strat_lbc_source != i_strat_lbc_off)))) || ukca_config.l_enable_diag_um) || ukca_config.l_support_ems_gridbox_units)) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_grid_surf_area;
        fld_info(n).group = group_flat_real;
      }
    }
    if (ukca_config.l_ukca_qch4inter) {
      throw std::runtime_error("init_environment_req: lines 1010-1014 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_seawater_dms) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_dms_sea_conc;
        fld_info(n).group = group_flat_real;
      }
    }
    if (glomap_config.l_ukca_prim_moc) {
      n = (n + 1);
      if ((n <= n_max)) {
        fld_names(n) = fldname_chloro_sea;
        fld_info(n).group = group_flat_real;
      }
    }
    if (glomap_config.l_ukca_primdu) {
      n = (n + glomap_config.n_dust_emissions);
      if ((n <= n_max)) {
        if ((glomap_config.n_dust_emissions == 6)) {
          fld_names((n - 5)) = fldname_dust_flux_div1;
          fld_names((n - 4)) = fldname_dust_flux_div2;
          fld_names((n - 3)) = fldname_dust_flux_div3;
          fld_names((n - 2)) = fldname_dust_flux_div4;
          fld_names((n - 1)) = fldname_dust_flux_div5;
          fld_names(n) = fldname_dust_flux_div6;
          for (int _i8 = (n - 5); _i8 <= n; ++_i8)
            fld_info(_i8).group = group_flat_real;
        } else {
          throw std::runtime_error("init_environment_req: lines 1049-1055 not ported (not run in the BOMEX reference)");
        }
      }
    }
    if ((ukca_config.i_ukca_light_param == i_light_param_ext)) {
      throw std::runtime_error("init_environment_req: lines 1062-1067 not ported (not run in the BOMEX reference)");
    }
  }
  if ((((((!ukca_config.l_ukca_emissions_off)) || ukca_config.l_ukca_intdd) || glomap_config.l_ddepaer) || (ukca_config.i_photol_scheme == ukca_config.i_photol_scheme_fastjx))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_land_sea_mask;
      fld_info(n).group = group_flat_logical;
    }
  }
  if (ukca_config.l_ukca_intdd) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_stcon;
      fld_info(n).group = group_flatpft_real;
      fld_info(n).ubound_dim3 = ukca_config.npft;
    }
  }
  if (ukca_config.l_ukca_so2ems_plumeria) {
    throw std::runtime_error("init_environment_req: lines 1104-1109 not ported (not run in the BOMEX reference)");
  }
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_theta;
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_q;
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_qcf;
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_qcl;
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_exner_theta_levels;
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_p_rho_levels;
  n = (n + 1);
  if ((n <= n_max)) fld_names(n) = fldname_p_theta_levels;
  n = (n + 1);
  if ((n <= n_max)) {
    fld_names(n) = fldname_cloud_frac;
    if ((!ukca_config.l_fix_ukca_cloud_frac)) {
      fld_info(n).lbound_dim3 = tdims.k_start;
    }
  }
  if (((((!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems)))) || (((!glomap_config.l_no3_prod_in_aero_step) && ((glomap_config.l_ukca_fine_no3_prod || glomap_config.l_ukca_coarse_no3_prod))))) || (((ukca_config.l_ukca_het_psc && ukca_config.l_ukca_sa_clim) && ukca_config.l_use_classic_so4)))) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_rho_r2;
  }
  if ((!ukca_config.l_fix_tropopause_level)) {
    throw std::runtime_error("init_environment_req: lines 1158-1159 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.i_photol_scheme == ukca_config.i_photol_scheme_fastjx)) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_conv_cloud_amount;
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_area_cloud_fraction;
  }
  if (((((((!ukca_config.l_ukca_wetdep_off)) || ukca_config.l_ukca_strat) || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_ls_rain3d;
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_ls_snow3d;
    if (ukca_config.l_param_conv) {
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = fldname_conv_rain3d;
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = fldname_conv_snow3d;
    }
  }
  if (ukca_config.l_ukca_sa_clim) {
    throw std::runtime_error("init_environment_req: lines 1198-1199 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_use_classic_so4) {
    throw std::runtime_error("init_environment_req: lines 1205-1208 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_classic_hetchem && ukca_config.l_use_classic_soot)) {
    throw std::runtime_error("init_environment_req: lines 1215-1218 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_classic_hetchem && ukca_config.l_use_classic_ocff)) {
    throw std::runtime_error("init_environment_req: lines 1222-1225 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_classic_hetchem && ukca_config.l_use_classic_biogenic)) {
    throw std::runtime_error("init_environment_req: lines 1229-1230 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_classic_hetchem && ukca_config.l_use_classic_seasalt)) {
    throw std::runtime_error("init_environment_req: lines 1234-1237 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_chem_environ_co2_fld && [&]() { for (int _i9 = speci.lb(1); _i9 <= speci.ub(1); ++_i9) if ((fstreq(std::string(speci(_i9)), std::string("CO2       ")))) return true; return false; }())) {
    throw std::runtime_error("init_environment_req: lines 1242-1243 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
    { const int _e10 = ctype.size();
    for (i = 1; i <= _e10; ++i) {
      if ((fstreq(std::string(ctype(i)), std::string("CF")))) {
        { const auto _c11 = speci(i);
        if (fstreq(std::string(_c11), std::string("HO2      "))) {
          n = (n + 1);
          if ((n <= n_max)) fld_names(n) = fldname_ho2_offline;
        }
        else if (fstreq(std::string(_c11), std::string("NO3      "))) {
          n = (n + 1);
          if ((n <= n_max)) fld_names(n) = fldname_no3_offline;
        }
        else if (fstreq(std::string(_c11), std::string("O3       "))) {
          n = (n + 1);
          if ((n <= n_max)) fld_names(n) = fldname_o3_offline;
        }
        else if (fstreq(std::string(_c11), std::string("OH       "))) {
          n = (n + 1);
          if ((n <= n_max)) fld_names(n) = fldname_oh_offline;
        }
        else {
        }
        }
      }
    } }
    if ([&]() { for (int _i12 = speci.lb(1); _i12 <= speci.ub(1); ++_i12) if ((fstreq(std::string(speci(_i12)), std::string("H2O2     ")))) return true; return false; }()) {
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = fldname_h2o2_offline;
    }
  } else if ((((((ukca_config.l_ukca_trop || ukca_config.l_ukca_raq) || ukca_config.l_ukca_raqaero) || ukca_config.l_ukca_tropisop)) && (ukca_config.nlev_above_trop_o3_env < ukca_config.model_levels))) {
    throw std::runtime_error("init_environment_req: lines 1281-1285 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_environ_rel_humid) {
    if (((ukca_config.l_ukca_chem || glomap_config.l_mode_bhn_on) || ukca_config.l_ukca_so2ems_plumeria)) {
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = fldname_rel_humid_frac;
    }
    if (ukca_config.l_ukca_mode) {
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = fldname_rel_humid_frac_clr;
    }
    if ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) {
      n = (n + 1);
      if ((n <= n_max)) fld_names(n) = fldname_qsvp;
    }
  }
  if ((((((!ukca_config.l_environ_rel_humid)) && ukca_config.l_ukca_mode)) || glomap_config.l_aero_rainout)) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_cloud_liq_frac;
  }
  if (glomap_config.l_aero_rainout) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_autoconv;
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_accretion;
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_rim_cry;
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_rim_agg;
  }
  if (glomap_config.l_6bin_dust_no3) {
    throw std::runtime_error("init_environment_req: lines 1334-1345 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_2bin_dust_no3) {
    throw std::runtime_error("init_environment_req: lines 1350-1353 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_enable_diag_um && ukca_config.l_ukca_mode)) {
    throw std::runtime_error("init_environment_req: lines 1359-1362 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_asad_chem_diags_support || ukca_config.l_enable_diag_um)) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_grid_volume;
    }
  }
  if (ukca_config.l_use_gridbox_mass) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_grid_airmass;
    }
  }
  if ((ukca_config.l_support_ems_vertprof || ((ukca_config.l_enable_diag_um && ukca_config.l_ukca_mode)))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_interf_z;
      fld_info(n).group = group_fullht0_real;
      fld_info(n).lbound_dim3 = 0;
    }
  }
  if ((((!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems)))) || (((!glomap_config.l_no3_prod_in_aero_step) && ((glomap_config.l_ukca_fine_no3_prod || glomap_config.l_ukca_coarse_no3_prod)))))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_exner_rho_levels;
      fld_info(n).group = group_fullhtp1_real;
      fld_info(n).ubound_dim3 = (ukca_config.model_levels + 1);
    }
  }
  if ((!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems)))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_rhokh_rdz;
      fld_info(n).group = group_bllev_real;
      fld_info(n).lbound_dim3 = 2;
      fld_info(n).ubound_dim3 = ukca_config.bl_levels;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_dtrdz;
      fld_info(n).group = group_bllev_real;
      fld_info(n).ubound_dim3 = ukca_config.bl_levels;
    }
  }
  if ((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) {
    n = (n + 1);
    if ((n <= n_max)) fld_names(n) = fldname_vertvel;
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_bl_tke;
      fld_info(n).group = group_bllev_real;
      fld_info(n).ubound_dim3 = (ukca_config.bl_levels - 1);
    }
  }
  if ((!((ukca_config.l_ukca_emissions_off || ukca_config.l_suppress_ems)))) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_we_lim;
      fld_info(n).group = group_entlev_real;
      fld_info(n).ubound_dim3 = ukca_config.nlev_ent_tr_mix;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_t_frac;
      fld_info(n).group = group_entlev_real;
      fld_info(n).ubound_dim3 = ukca_config.nlev_ent_tr_mix;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_zrzi;
      fld_info(n).group = group_entlev_real;
      fld_info(n).ubound_dim3 = ukca_config.nlev_ent_tr_mix;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_we_lim_dsc;
      fld_info(n).group = group_entlev_real;
      fld_info(n).ubound_dim3 = ukca_config.nlev_ent_tr_mix;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_t_frac_dsc;
      fld_info(n).group = group_entlev_real;
      fld_info(n).ubound_dim3 = ukca_config.nlev_ent_tr_mix;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_zrzi_dsc;
      fld_info(n).group = group_entlev_real;
      fld_info(n).ubound_dim3 = ukca_config.nlev_ent_tr_mix;
    }
  }
  if (ukca_config.l_ukca_intdd) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_soil_moisture_layer1;
      fld_info(n).group = group_land_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).l_land_only = true;
    }
  }
  if (ukca_config.l_ctile) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_fland;
      fld_info(n).group = group_land_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).l_land_only = true;
    }
  }
  if ((!ukca_config.l_ukca_emissions_off)) {
    { const int _e13 = em_chem_spec.size();
    for (i = 1; i <= _e13; ++i) {
      l_req_emiss = false;
      use_fldname = "";
      { const auto _c14 = ftrim(std::string(fadjustl(std::string(em_chem_spec(i)))));
      if (fstreq(std::string(_c14), std::string("C5H8"))) {
        if (ukca_config.l_ukca_ibvoc) {
          l_req_emiss = true;
          use_fldname = fldname_ibvoc_isoprene;
        }
      }
      else if (fstreq(std::string(_c14), std::string("Monoterp"))) {
        if (ukca_config.l_ukca_ibvoc) {
          l_req_emiss = true;
          use_fldname = fldname_ibvoc_terpene;
        }
      }
      else if (fstreq(std::string(_c14), std::string("MeOH")) || fstreq(std::string(_c14), std::string("CH3OH"))) {
        if (ukca_config.l_ukca_ibvoc) {
          l_req_emiss = true;
          use_fldname = fldname_ibvoc_methanol;
        }
      }
      else if (fstreq(std::string(_c14), std::string("Me2CO"))) {
        if (ukca_config.l_ukca_ibvoc) {
          l_req_emiss = true;
          use_fldname = fldname_ibvoc_acetone;
        }
      }
      else if (fstreq(std::string(_c14), std::string("BC_biomass"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_bc;
        }
      }
      else if (fstreq(std::string(_c14), std::string("CH4"))) {
        if (((ukca_config.l_ukca_inferno && ukca_config.l_ukca_inferno_ch4) && (!ukca_config.l_ukca_prescribech4))) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_ch4;
        }
      }
      else if (fstreq(std::string(_c14), std::string("CO"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_co;
        }
      }
      else if (fstreq(std::string(_c14), std::string("NO"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_nox;
        }
      }
      else if (fstreq(std::string(_c14), std::string("OM_biomass"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_oc;
        }
      }
      else if (fstreq(std::string(_c14), std::string("SO2_nat"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_so2;
        }
      }
      else if (fstreq(std::string(_c14), std::string("C2H4"))) {
        throw std::runtime_error("init_environment_req: lines 1597-1600 not ported (not run in the BOMEX reference)");
      }
      else if (fstreq(std::string(_c14), std::string("C2H6"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_c2h6;
        }
      }
      else if (fstreq(std::string(_c14), std::string("C3H8"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_c3h8;
        }
      }
      else if (fstreq(std::string(_c14), std::string("HCHO"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_hcho;
        }
      }
      else if (fstreq(std::string(_c14), std::string("MeCHO"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_mecho;
        }
      }
      else if (fstreq(std::string(_c14), std::string("NH3"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_nh3;
        }
      }
      else if (fstreq(std::string(_c14), std::string("DMS"))) {
        if (ukca_config.l_ukca_inferno) {
          l_req_emiss = true;
          use_fldname = fldname_inferno_dms;
        }
      }
      }
      if (l_req_emiss) {
        throw std::runtime_error("init_environment_req: lines 1641-1647 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  if (ukca_config.l_ukca_intdd) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_frac_types;
      fld_info(n).group = group_landtile_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).ubound_dim2 = ukca_config.ntype;
      fld_info(n).l_land_only = true;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_tstar_tile;
      fld_info(n).group = group_landtile_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).ubound_dim2 = ukca_config.ntype;
      fld_info(n).l_land_only = true;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_z0tile_lp;
      fld_info(n).group = group_landtile_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).ubound_dim2 = ukca_config.ntype;
      fld_info(n).l_land_only = true;
    }
  }
  if (ukca_config.l_ukca_intdd) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_l_tile_active;
      fld_info(n).group = group_landtile_logical;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).ubound_dim2 = ukca_config.ntype;
      fld_info(n).l_land_only = true;
    }
  }
  if (ukca_config.l_ukca_intdd) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_laift_lp;
      fld_info(n).group = group_landpft_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).ubound_dim2 = ukca_config.npft;
      fld_info(n).l_land_only = true;
    }
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_canhtft_lp;
      fld_info(n).group = group_landpft_real;
      fld_info(n).ubound_dim1 = no_bound_value;
      fld_info(n).ubound_dim2 = ukca_config.npft;
      fld_info(n).l_land_only = true;
    }
  }
  if (ukca_config.l_use_photolysis) {
    n = (n + 1);
    if ((n <= n_max)) {
      fld_names(n) = fldname_photol_rates;
      fld_info(n).group = group_fullhtphot_real;
      fld_info(n).ubound_dim1 = ukca_config.row_length;
      fld_info(n).ubound_dim2 = ukca_config.rows;
      fld_info(n).ubound_dim3 = ukca_config.model_levels;
      fld_info(n).ubound_dim4 = ratj_defs.size();
    }
  }
  if ((n > n_max)) {
    throw std::runtime_error("init_environment_req: lines 1738-1744 not ported (not run in the BOMEX reference)");
  }
  environ_field_varnames = A1<std::string>(1, n);
  for (int _i15 = environ_field_varnames.lb(1); _i15 <= environ_field_varnames.ub(1); ++_i15)
    environ_field_varnames(_i15) = fld_names((_i15 - (environ_field_varnames.lb(1)) + (1)));
  environ_field_info = A1<env_field_info_type>(1, n);
  for (int _i16 = environ_field_info.lb(1); _i16 <= environ_field_info.ub(1); ++_i16)
    environ_field_info(_i16) = fld_info((_i16 - (environ_field_info.lb(1)) + (1)));
  environ_field_ptrs = A1<env_field_ptrs_type>(1, n);
  { const int _e17 = n;
  for (i = 1; i <= _e17; ++i) {
  } }
  l_environ_field_available = A1<lg>(1, n);
  for (int _i18 = l_environ_field_available.lb(1); _i18 <= l_environ_field_available.ub(1); ++_i18)
    l_environ_field_available(_i18) = false;
  l_environ_req_available = true;
  return;
}

// ukca_get_envgroup_varlists (ukca_environment_req_mod.f90 lines 1823-2056)
void ukca_get_envgroup_varlists(int& error_code, V1<std::string>* varnames_scalar_real_ptr_p, V1<std::string>* varnames_flat_integer_ptr_p, V1<std::string>* varnames_flat_real_ptr_p, V1<std::string>* varnames_flat_logical_ptr_p, V1<std::string>* varnames_flatpft_real_ptr_p, V1<std::string>* varnames_fullht_real_ptr_p, V1<std::string>* varnames_fullht0_real_ptr_p, V1<std::string>* varnames_fullhtp1_real_ptr_p, V1<std::string>* varnames_bllev_real_ptr_p, V1<std::string>* varnames_entlev_real_ptr_p, V1<std::string>* varnames_land_real_ptr_p, V1<std::string>* varnames_landtile_real_ptr_p, V1<std::string>* varnames_landtile_logical_ptr_p, V1<std::string>* varnames_landpft_real_ptr_p, V1<std::string>* varnames_fullhtphot_real_ptr_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_environment_req_mod::group_scalar_real;
  using ukca_environment_req_mod::group_flat_integer;
  using ukca_environment_req_mod::group_flat_real;
  using ukca_environment_req_mod::group_flat_logical;
  using ukca_environment_req_mod::group_flatpft_real;
  using ukca_environment_req_mod::group_fullht_real;
  using ukca_environment_req_mod::group_fullht0_real;
  using ukca_environment_req_mod::group_fullhtp1_real;
  using ukca_environment_req_mod::group_bllev_real;
  using ukca_environment_req_mod::group_entlev_real;
  using ukca_environment_req_mod::group_land_real;
  using ukca_environment_req_mod::group_landtile_real;
  using ukca_environment_req_mod::group_landtile_logical;
  using ukca_environment_req_mod::group_landpft_real;
  using ukca_environment_req_mod::group_fullhtphot_real;
  using ukca_environment_req_mod::environ_field_varnames_scalar_real;
  using ukca_environment_req_mod::environ_field_varnames_flat_integer;
  using ukca_environment_req_mod::environ_field_varnames_flat_real;
  using ukca_environment_req_mod::environ_field_varnames_flat_logical;
  using ukca_environment_req_mod::environ_field_varnames_flatpft_real;
  using ukca_environment_req_mod::environ_field_varnames_fullht_real;
  using ukca_environment_req_mod::environ_field_varnames_fullht0_real;
  using ukca_environment_req_mod::environ_field_varnames_fullhtp1_real;
  using ukca_environment_req_mod::environ_field_varnames_bllev_real;
  using ukca_environment_req_mod::environ_field_varnames_entlev_real;
  using ukca_environment_req_mod::environ_field_varnames_land_real;
  using ukca_environment_req_mod::environ_field_varnames_landtile_real;
  using ukca_environment_req_mod::environ_field_varnames_landtile_logical;
  using ukca_environment_req_mod::environ_field_varnames_landpft_real;
  using ukca_environment_req_mod::environ_field_varnames_fullhtphot_real;
  V1<std::string>& varnames_scalar_real_ptr = cm_opt(varnames_scalar_real_ptr_p);
  V1<std::string>& varnames_flat_integer_ptr = cm_opt(varnames_flat_integer_ptr_p);
  V1<std::string>& varnames_flat_real_ptr = cm_opt(varnames_flat_real_ptr_p);
  V1<std::string>& varnames_flat_logical_ptr = cm_opt(varnames_flat_logical_ptr_p);
  V1<std::string>& varnames_flatpft_real_ptr = cm_opt(varnames_flatpft_real_ptr_p);
  V1<std::string>& varnames_fullht_real_ptr = cm_opt(varnames_fullht_real_ptr_p);
  V1<std::string>& varnames_fullht0_real_ptr = cm_opt(varnames_fullht0_real_ptr_p);
  V1<std::string>& varnames_fullhtp1_real_ptr = cm_opt(varnames_fullhtp1_real_ptr_p);
  V1<std::string>& varnames_bllev_real_ptr = cm_opt(varnames_bllev_real_ptr_p);
  V1<std::string>& varnames_entlev_real_ptr = cm_opt(varnames_entlev_real_ptr_p);
  V1<std::string>& varnames_land_real_ptr = cm_opt(varnames_land_real_ptr_p);
  V1<std::string>& varnames_landtile_real_ptr = cm_opt(varnames_landtile_real_ptr_p);
  V1<std::string>& varnames_landtile_logical_ptr = cm_opt(varnames_landtile_logical_ptr_p);
  V1<std::string>& varnames_landpft_real_ptr = cm_opt(varnames_landpft_real_ptr_p);
  V1<std::string>& varnames_fullhtphot_real_ptr = cm_opt(varnames_fullhtphot_real_ptr_p);
  const std::string routinename = "UKCA_GET_ENVGROUP_VARLISTS";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((!l_environ_req_available)) {
    throw std::runtime_error("ukca_get_envgroup_varlists: lines 1905-1927 not ported (not run in the BOMEX reference)");
  }
  if ((varnames_scalar_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_scalar_real.allocated())) {
      setup_envgroup_varlist(group_scalar_real, environ_field_varnames_scalar_real);
    }
    varnames_scalar_real_ptr = environ_field_varnames_scalar_real.view();
  }
  if ((varnames_flat_integer_ptr_p != nullptr)) {
    if ((!environ_field_varnames_flat_integer.allocated())) {
      setup_envgroup_varlist(group_flat_integer, environ_field_varnames_flat_integer);
    }
    varnames_flat_integer_ptr = environ_field_varnames_flat_integer.view();
  }
  if ((varnames_flat_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_flat_real.allocated())) {
      setup_envgroup_varlist(group_flat_real, environ_field_varnames_flat_real);
    }
    varnames_flat_real_ptr = environ_field_varnames_flat_real.view();
  }
  if ((varnames_flat_logical_ptr_p != nullptr)) {
    if ((!environ_field_varnames_flat_logical.allocated())) {
      setup_envgroup_varlist(group_flat_logical, environ_field_varnames_flat_logical);
    }
    varnames_flat_logical_ptr = environ_field_varnames_flat_logical.view();
  }
  if ((varnames_flatpft_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_flatpft_real.allocated())) {
      setup_envgroup_varlist(group_flatpft_real, environ_field_varnames_flatpft_real);
    }
    varnames_flatpft_real_ptr = environ_field_varnames_flatpft_real.view();
  }
  if ((varnames_fullht_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_fullht_real.allocated())) {
      setup_envgroup_varlist(group_fullht_real, environ_field_varnames_fullht_real);
    }
    varnames_fullht_real_ptr = environ_field_varnames_fullht_real.view();
  }
  if ((varnames_fullht0_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_fullht0_real.allocated())) {
      setup_envgroup_varlist(group_fullht0_real, environ_field_varnames_fullht0_real);
    }
    varnames_fullht0_real_ptr = environ_field_varnames_fullht0_real.view();
  }
  if ((varnames_fullhtp1_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_fullhtp1_real.allocated())) {
      setup_envgroup_varlist(group_fullhtp1_real, environ_field_varnames_fullhtp1_real);
    }
    varnames_fullhtp1_real_ptr = environ_field_varnames_fullhtp1_real.view();
  }
  if ((varnames_bllev_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_bllev_real.allocated())) {
      setup_envgroup_varlist(group_bllev_real, environ_field_varnames_bllev_real);
    }
    varnames_bllev_real_ptr = environ_field_varnames_bllev_real.view();
  }
  if ((varnames_entlev_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_entlev_real.allocated())) {
      setup_envgroup_varlist(group_entlev_real, environ_field_varnames_entlev_real);
    }
    varnames_entlev_real_ptr = environ_field_varnames_entlev_real.view();
  }
  if ((varnames_land_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_land_real.allocated())) {
      setup_envgroup_varlist(group_land_real, environ_field_varnames_land_real);
    }
    varnames_land_real_ptr = environ_field_varnames_land_real.view();
  }
  if ((varnames_landtile_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_landtile_real.allocated())) {
      setup_envgroup_varlist(group_landtile_real, environ_field_varnames_landtile_real);
    }
    varnames_landtile_real_ptr = environ_field_varnames_landtile_real.view();
  }
  if ((varnames_landtile_logical_ptr_p != nullptr)) {
    if ((!environ_field_varnames_landtile_logical.allocated())) {
      setup_envgroup_varlist(group_landtile_logical, environ_field_varnames_landtile_logical);
    }
    varnames_landtile_logical_ptr = environ_field_varnames_landtile_logical.view();
  }
  if ((varnames_landpft_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_landpft_real.allocated())) {
      setup_envgroup_varlist(group_landpft_real, environ_field_varnames_landpft_real);
    }
    varnames_landpft_real_ptr = environ_field_varnames_landpft_real.view();
  }
  if ((varnames_fullhtphot_real_ptr_p != nullptr)) {
    if ((!environ_field_varnames_fullhtphot_real.allocated())) {
      setup_envgroup_varlist(group_fullhtphot_real, environ_field_varnames_fullhtphot_real);
    }
    varnames_fullhtphot_real_ptr = environ_field_varnames_fullhtphot_real.view();
  }
  return;
}

// clear_environment_req (ukca_environment_req_mod.f90 lines 2636-2697)
void clear_environment_req() {
  const std::string routinename = "CLEAR_ENVIRONMENT_REQ";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("clear_environment_req: lines 2654-2696 not ported (not run in the BOMEX reference)");
}

// setup_envgroup_varlist (ukca_environment_req_mod.f90 lines 2060-2104)
void setup_envgroup_varlist(int group, A1<std::string>& varnames) {
  using ukca_environment_fields_mod::environ_field_info;
  using ukca_environment_req_mod::environ_field_varnames;
  const std::string routinename = "SETUP_ENVGROUP_VARLIST";
  [[maybe_unused]] int n_req = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  n_req = environ_field_varnames.size();
  n = 0;
  { const int _e1 = n_req;
  for (i = 1; i <= _e1; ++i) {
    if ((environ_field_info(i).group == group)) n = (n + 1);
  } }
  varnames = A1<std::string>(1, n);
  n = 0;
  { const int _e2 = n_req;
  for (i = 1; i <= _e2; ++i) {
    if ((environ_field_info(i).group == group)) {
      n = (n + 1);
      varnames(n) = environ_field_varnames(i);
    }
  } }
  return;
}

// environ_field_index (ukca_environment_req_mod.f90 lines 2108-2145)
int environ_field_index(std::string varname) {
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_environment_req_mod::environ_field_varnames;
  const std::string routinename = "ENVIRON_FIELD_INDEX";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] lg found = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int environ_field_index = uninit_value<int>();
  environ_field_index = 0;
  if (l_environ_req_available) {
    found = false;
    i = 0;
    { while (((i < environ_field_varnames.size()) && ((!found)))) {
      i = (i + 1);
      found = ((fstreq(std::string(varname), std::string(environ_field_varnames(i)))));
    } }
    if (found) environ_field_index = i;
  }
  return environ_field_index;
  return environ_field_index;
}

// environ_field_available (ukca_environment_req_mod.f90 lines 2212-2249)
lg environ_field_available(std::string varname) {
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_req_mod::l_environ_req_available;
  using ukca_environment_req_mod::environ_field_varnames;
  const std::string routinename = "ENVIRON_FIELD_AVAILABLE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  lg environ_field_available = uninit_value<lg>();
  environ_field_available = false;
  if (l_environ_req_available) {
    { const int _e1 = environ_field_varnames.size();
    for (i = 1; i <= _e1; ++i) {
      if ((fstreq(std::string(varname), std::string(environ_field_varnames(i))))) {
        environ_field_available = l_environ_field_available(i);
        goto check_varnames_exit;
      }
    } }
    check_varnames_exit:;
  }
  return environ_field_available;
  return environ_field_available;
}

// check_environment_availability (ukca_environment_req_mod.f90 lines 2149-2208)
void check_environment_availability(int& n_fld_present, int& n_fld_missing, V1<lg>* availability_ptr_p) {
  using ukca_environment_fields_mod::l_environ_field_available;
  using ukca_environment_req_mod::l_environ_req_available;
  V1<lg>& availability_ptr = cm_opt(availability_ptr_p);
  const std::string routinename = "CHECK_ENVIRONMENT_AVAILABILITY";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_environ_req_available) {
    n_fld_present = 0;
    n_fld_missing = 0;
    { const int _e1 = l_environ_field_available.size();
    for (i = 1; i <= _e1; ++i) {
      if (l_environ_field_available(i)) {
        n_fld_present = (n_fld_present + 1);
      } else {
        n_fld_missing = (n_fld_missing + 1);
      }
    } }
    if ((availability_ptr_p != nullptr)) availability_ptr = l_environ_field_available.view();
  } else {
    throw std::runtime_error("check_environment_availability: lines 2201-2203 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
