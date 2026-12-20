// um_ukca_init_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/um_ukca_init_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/chemistry_config_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_diags_mod.hpp"
#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_nmspec_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/ukca_scavenging_mod.hpp"
#include "ukca/modules/ukca_config_specification_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/um_ukca_init_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/modules/photol_config_specification_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/section_choice_config_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "ukca/modules/chemistry_constants_mod.hpp"
#include "science/physics_schemes/um/modules/microphysics_config_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/modules/dms_flux_mod_4a.hpp"
#include "jules/modules/c_rmol_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "ukca/gen/ukca_setup_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/ukca_scavenging_mod.hpp"
#include "ukca/gen/ukca_tracers_mod.hpp"
#include "ukca/gen/ukca_ntp_mod.hpp"
#include "ukca/gen/ukca_environment_req_mod.hpp"
#include "ukca/gen/ukca_emiss_api_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_config_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "ukca/modules/photol_fieldname_mod.hpp"
#include "ukca/modules/fastjx_data.hpp"
#include "ukca/modules/ukca_parpho_mod.hpp"
#include "ukca/gen/ukca_chem_defs_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/hand/fastjx_inphot.hpp"  // hand
#include "ukca/gen/photol_setup_mod.hpp"
#include "ukca/gen/photol_environment_mod.hpp"

namespace lfric::physics::uk {

// aerosol_ukca_dust_only_init (um_ukca_init_mod.f90 lines 1837-2127)
void aerosol_ukca_dust_only_init(int row_length, int rows, int model_levels, int bl_levels, double timestep, lg l_param_conv) {
  using aerosol_config_mod::ukca_mode_seg_size;
  using chemistry_config_mod::ukca_chem_full_chunk_size;
  using constants_mod::imdi;
  using mphys_diags_mod::l_praut_diag;
  using mphys_diags_mod::l_pracw_diag;
  using mphys_diags_mod::l_piacw_diag;
  using mphys_diags_mod::l_psacw_diag;
  using bl_diags_mod::bl_diag;
  using ukca_nmspec_mod::nm_spec_active;
  using ukca_nmspec_mod::nmspec_len;
  using ukca_option_mod::i_mode_nucscav;
  using ukca_option_mod::l_ukca_plume_scav;
  using ukca_scavenging_mod::tracer_info;
  const auto& ukca_chem_off = ukca_config_specification_mod::i_ukca_chem_off;
  const auto& ukca_i_du_2mode = ukca_config_specification_mod::i_du_2mode;
  using um_ukca_init_mod::nlev_ent_tr_mix;
  using um_ukca_init_mod::n_emiss_slots;
  using um_ukca_init_mod::required_2d_emissions;
  using um_ukca_init_mod::fldname_autoconv;
  using um_ukca_init_mod::fldname_accretion;
  using um_ukca_init_mod::fldname_rim_cry;
  using um_ukca_init_mod::fldname_rim_agg;
  using um_ukca_init_mod::fldname_bl_tke;
  using um_ukca_init_mod::tracer_names;
  using um_ukca_init_mod::i_chem_timestep;
  using um_ukca_init_mod::env_names_fullht_real;
  using um_ukca_init_mod::env_names_bllev_real;
  using um_ukca_init_mod::emiss_names;
  using um_ukca_init_mod::emiss_names_flat;
  using um_ukca_init_mod::emiss_names_fullht;
  const std::string emiss_units = "kg m-2 s-1";
  [[maybe_unused]] int emiss_id = uninit_value<int>();
  [[maybe_unused]] int n_emissions = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_previous = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] lg l_three_dim = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  std::string long_name;
  [[maybe_unused]] A1<std::string> tmp_names;
  std::string field_varname;
  [[maybe_unused]] int ukca_errcode = uninit_value<int>();
  std::string ukca_errmsg;
  std::string ukca_errproc;
  [[maybe_unused]] int i_ukca_mode_seg_size = uninit_value<int>();
  i_ukca_mode_seg_size = 4;
  if ((ukca_mode_seg_size != imdi)) {
    i_ukca_mode_seg_size = ukca_mode_seg_size;
  }
  ukca_setup(ukca_errcode, &row_length, &rows, &model_levels, &bl_levels, cm_tmp(nlev_ent_tr_mix), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(ukca_chem_off), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &i_chem_timestep, cm_tmp(0), nullptr, nullptr, nullptr, nullptr, nullptr, ptr(ukca_chem_full_chunk_size), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(15), &i_ukca_mode_seg_size, cm_tmp(ukca_i_du_2mode), nullptr, cm_tmp(i_mode_nucscav), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &timestep, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(true)), cm_tmp(lg(true)), nullptr, nullptr, nullptr, cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(l_param_conv)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg((!(l_ukca_plume_scav)))), nullptr, cm_tmp(lg(true)), nullptr, nullptr, cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(false)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(false)), nullptr, cm_tmp(lg(true)), &uk_procedure_token  /* procedure bl_tracer_mix */, nullptr, nullptr, nullptr, &ukca_errmsg, &ukca_errproc);
  if ((ukca_errcode != 0)) {
    throw std::runtime_error("aerosol_ukca_dust_only_init: lines 1954-1957 not ported (not run in the BOMEX reference)");
  }
  set_ukca_field_lists();
  if (l_ukca_plume_scav) {
    n = tracer_names.size();
    nm_spec_active = A1<std::string>(1, n);
    { const int _e1 = n;
    for (i = 1; i <= _e1; ++i) {
      nm_spec_active(i) = fsubstr(tracer_names(i), 1, nmspec_len);
    } }
    ukca_set_conv_indices();
    tracer_info.i_ukca_first = 1;
    tracer_info.i_ukca_last = n;
  }
  if ([&]() { for (int _i2 = env_names_fullht_real.lb(1); _i2 <= env_names_fullht_real.ub(1); ++_i2) if ((fstreq(std::string(env_names_fullht_real(_i2)), std::string(fldname_autoconv)))) return true; return false; }()) l_praut_diag = true;
  if ([&]() { for (int _i3 = env_names_fullht_real.lb(1); _i3 <= env_names_fullht_real.ub(1); ++_i3) if ((fstreq(std::string(env_names_fullht_real(_i3)), std::string(fldname_accretion)))) return true; return false; }()) l_pracw_diag = true;
  if ([&]() { for (int _i4 = env_names_fullht_real.lb(1); _i4 <= env_names_fullht_real.ub(1); ++_i4) if ((fstreq(std::string(env_names_fullht_real(_i4)), std::string(fldname_rim_cry)))) return true; return false; }()) l_piacw_diag = true;
  if ([&]() { for (int _i5 = env_names_fullht_real.lb(1); _i5 <= env_names_fullht_real.ub(1); ++_i5) if ((fstreq(std::string(env_names_fullht_real(_i5)), std::string(fldname_rim_agg)))) return true; return false; }()) l_psacw_diag = true;
  if ([&]() { for (int _i6 = env_names_bllev_real.lb(1); _i6 <= env_names_bllev_real.ub(1); ++_i6) if ((fstreq(std::string(env_names_bllev_real(_i6)), std::string(fldname_bl_tke)))) return true; return false; }()) bl_diag.l_request_tke = true;
  n_emissions = emiss_names.size();
  tmp_names = A1<std::string>(1, n_emissions);
  n_emiss_slots = 0;
  { const int _e7 = emiss_names.size();
  for (i = 1; i <= _e7; ++i) {
    { const int _e8 = (((5) - (1) + 1));
    for (j = 1; j <= _e8; ++j) {
      throw std::runtime_error("aerosol_ukca_dust_only_init: lines 2015-2017 not ported (not run in the BOMEX reference)");
    } }
  } }
  n = 0;
  { const int _e9 = n_emissions;
  for (i = 1; i <= _e9; ++i) {
    if ([&]() { for (int _i10 = 1; _i10 <= 4; ++_i10) if ((fstreq(std::string(required_2d_emissions(_i10)), std::string(emiss_names(i))))) return true; return false; }()) {
      throw std::runtime_error("aerosol_ukca_dust_only_init: lines 2026-2073 not ported (not run in the BOMEX reference)");
    }
  } }
  emiss_names_flat = A1<std::string>(1, n);
  { const int _e11 = n;
  for (i = 1; i <= _e11; ++i) {
    emiss_names_flat(i) = tmp_names(i);
  } }
  n_previous = n;
  n = 0;
  { const int _e12 = n_emissions;
  for (i = 1; i <= _e12; ++i) {
    if ((fstreq(std::string(emiss_names(i)), std::string("SO2_nat")))) {
      throw std::runtime_error("aerosol_ukca_dust_only_init: lines 2091-2116 not ported (not run in the BOMEX reference)");
    }
  } }
  emiss_names_fullht = A1<std::string>(1, n);
  { const int _e13 = n;
  for (i = 1; i <= _e13; ++i) {
    emiss_names_fullht(i) = tmp_names(i);
  } }
}

// um_ukca_init_ukca_init (um_ukca_init_mod.f90 lines 809-1329)
void um_ukca_init_ukca_init(int row_length, int rows, int model_levels, int bl_levels, int ntype, int npft, int i_brd_leaf, int i_ndl_leaf, int i_c3_grass, int i_c4_grass, int i_shrub, int i_urban, int i_lake, int i_soil, int i_ice, double dzsoil_layer1, double timestep, lg l_param_conv) {
  using ukca_mode_setup::i_ukca_bc_tuned;
  const auto& photol_off = photol_config_specification_mod::i_scheme_nophot;
  const auto& photol_strat_only = photol_config_specification_mod::i_scheme_photol_strat;
  const auto& photol_2d = photol_config_specification_mod::i_scheme_phot2d;
  const auto& photol_fastjx = photol_config_specification_mod::i_scheme_fastjx;
  using aerosol_config_mod::glomap_mode;
  using aerosol_config_mod::glomap_mode_ukca;
  using aerosol_config_mod::easyaerosol_cdnc;
  using aerosol_config_mod::ukca_mode_seg_size;
  using aerosol_config_mod::ukca_scale_marine_pom_ems;
  using aerosol_config_mod::marine_pom_ems_scaling;
  using aerosol_config_mod::ukca_scale_sea_salt_ems;
  using aerosol_config_mod::sea_salt_ems_scaling;
  using aerosol_config_mod::mode_setup;
  using aerosol_config_mod::mode_setup_subcocssdu_7mode;
  using aerosol_config_mod::mode_setup_duonly_2mode;
  using aerosol_config_mod::l_dust_mp_ageing;
  using section_choice_config_mod::aerosol;
  using section_choice_config_mod::aerosol_um;
  using chemistry_config_mod::chem_scheme;
  using chemistry_config_mod::chem_scheme_offline_ox;
  using chemistry_config_mod::chem_scheme_strattrop;
  using chemistry_config_mod::chem_scheme_strat_test;
  using chemistry_config_mod::l_ukca_ro2_ntp;
  using chemistry_config_mod::l_ukca_asad_full;
  using chemistry_config_mod::i_chem_timestep_halvings;
  using chemistry_config_mod::l_ukca_quasinewton;
  using chemistry_config_mod::l_ukca_linox_scaling;
  using chemistry_config_mod::lightnox_scale_fac;
  using chemistry_config_mod::i_ukca_chem_version;
  using chemistry_config_mod::photol_scheme_off;
  using constants_mod::imdi;
  using water_constants_mod::tfs;
  using water_constants_mod::rho_water;
  using water_constants_mod::rhosea;
  const auto& latent_heat_cw = water_constants_mod::lc;
  using chemistry_constants_mod::avogadro;
  using chemistry_constants_mod::boltzmann;
  using chemistry_constants_mod::rho_so4;
  using mphys_diags_mod::l_praut_diag;
  using mphys_diags_mod::l_pracw_diag;
  using mphys_diags_mod::l_piacw_diag;
  using mphys_diags_mod::l_psacw_diag;
  using bl_diags_mod::bl_diag;
  using ukca_nmspec_mod::nm_spec_active;
  using ukca_nmspec_mod::nmspec_len;
  using ukca_option_mod::i_mode_nucscav;
  using ukca_option_mod::l_ukca_plume_scav;
  using ukca_scavenging_mod::tracer_info;
  using microphysics_config_mod::microphysics_casim;
  using microphysics_config_mod::casim_activation;
  using microphysics_config_mod::casim_activation_arg;
  using dms_flux_mod_4a::i_liss_merlivat;
  using c_rmol::rmol;
  const auto& ukca_chem_off = ukca_config_specification_mod::i_ukca_chem_off;
  const auto& ukca_chem_offline = ukca_config_specification_mod::i_ukca_chem_offline;
  const auto& ukca_activation_arg = ukca_config_specification_mod::i_ukca_activation_arg;
  const auto& ukca_activation_off = ukca_config_specification_mod::i_ukca_activation_off;
  const auto& ukca_strat_lbc_env = ukca_config_specification_mod::i_strat_lbc_env;
  const auto& ukca_i_sussbcocdu_7mode = ukca_config_specification_mod::i_sussbcocdu_7mode;
  const auto& ukca_i_du_2mode = ukca_config_specification_mod::i_du_2mode;
  using um_ukca_init_mod::nlev_ent_tr_mix;
  using um_ukca_init_mod::i_no_overwrt;
  using um_ukca_init_mod::fldname_autoconv;
  using um_ukca_init_mod::fldname_accretion;
  using um_ukca_init_mod::fldname_rim_cry;
  using um_ukca_init_mod::fldname_rim_agg;
  using um_ukca_init_mod::fldname_bl_tke;
  using um_ukca_init_mod::tracer_names;
  using um_ukca_init_mod::i_chem_timestep;
  using um_ukca_init_mod::env_names_fullht_real;
  using um_ukca_init_mod::env_names_bllev_real;
  using um_ukca_init_mod::i_mode_setup_local;
  const std::string emiss_units = "kg m-2 s-1";
  const int photol_err_return = 3;
  const int trop_level_for_diags = 42;
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  static int i_tmp_ukca_chem = ukca_chem_off;
  [[maybe_unused]] int i_tmp_ukca_activation_scheme = uninit_value<int>();
  static int i_ukca_top_boundary_opt = i_no_overwrt;
  static int i_photol_scheme = photol_scheme_off;
  static lg l_ukca_ageair = false;
  static lg l_ukca_set_trace_gases = false;
  static lg l_chem_environ_gas_scalars = false;
  static lg l_ukca_photolysis = false;
  static lg l_ukca_prescribech4 = false;
  static lg l_ukca_chem_aero = false;
  static lg l_ukca_ro2_perm = false;
  static lg l_ukca_mode = false;
  static lg l_use_gridbox_mass = false;
  static lg l_use_gridbox_volume = false;
  static int i_ukca_light_param = 1;
  static int i_ukca_quasinewton_start = 2;
  static int i_ukca_quasinewton_end = 3;
  static int i_ukca_scenario = ukca_strat_lbc_env;
  [[maybe_unused]] int i_ukca_mode_seg_size = uninit_value<int>();
  [[maybe_unused]] double linox_scale_in = uninit_value<double>();
  const auto& cloud_scheme = cloud_config_mod::scheme;
  using cloud_config_mod::scheme_pc2;
  using extrusion_config_mod::number_of_layers;
  using chemistry_config_mod::chem_timestep;
  using chemistry_config_mod::top_bdy_opt;
  using chemistry_config_mod::top_bdy_opt_no_overwrt;
  using chemistry_config_mod::top_bdy_opt_overwrt_top_two_lev;
  using chemistry_config_mod::top_bdy_opt_overwrt_only_top_lev;
  using chemistry_config_mod::top_bdy_opt_overwrt_co_no_o3_top;
  using chemistry_config_mod::top_bdy_opt_overwrt_co_no_o3_h2o_top;
  using chemistry_config_mod::photol_scheme;
  using chemistry_config_mod::photol_scheme_fastjx;
  using chemistry_config_mod::photol_scheme_prescribed;
  using chemistry_config_mod::fastjx_mode;
  using chemistry_config_mod::fastjx_numwavel;
  using chemistry_config_mod::fastjx_prescutoff;
  const auto& ukca_chem_strattrop = ukca_config_specification_mod::i_ukca_chem_strattrop;
  using photol_fieldname_mod::photol_jlabel_len;
  const auto& photol_max_miesets = fastjx_data::a_;
  const auto& photol_n_solcyc_av = fastjx_data::n_solcyc_av;
  const auto& photol_sw_band_aer = fastjx_data::sw_band_aer;
  const auto& photol_sw_phases = fastjx_data::sw_phases;
  const auto& photol_max_wvl = fastjx_data::wx_;
  const auto& photol_max_crossec = fastjx_data::x_;
  const auto& photol_wvl_intervals = ukca_parpho_mod::jpwav;
  const auto& photol_num_tvals = ukca_parpho_mod::jptem;
  using um_ukca_init_mod::i_overwrt_top_two_lev;
  using um_ukca_init_mod::i_overwrt_only_top_lev;
  using um_ukca_init_mod::i_overwrt_co_no_o3_top;
  using um_ukca_init_mod::i_overwrt_co_no_o3_h2o_top;
  using um_ukca_init_mod::ratj_varnames;
  using um_ukca_init_mod::n_phot_spc;
  using um_ukca_init_mod::ratj_data;
  using um_ukca_init_mod::njval;
  using um_ukca_init_mod::nw1;
  using um_ukca_init_mod::nw2;
  using um_ukca_init_mod::fl;
  using um_ukca_init_mod::q1d;
  using um_ukca_init_mod::qo2;
  using um_ukca_init_mod::qo3;
  using um_ukca_init_mod::qqq;
  using um_ukca_init_mod::qrayl;
  using um_ukca_init_mod::tqq;
  using um_ukca_init_mod::wl;
  using um_ukca_init_mod::jtaumx;
  using um_ukca_init_mod::naa;
  using um_ukca_init_mod::atau;
  using um_ukca_init_mod::atau0;
  using um_ukca_init_mod::daa;
  using um_ukca_init_mod::paa;
  using um_ukca_init_mod::qaa;
  using um_ukca_init_mod::raa;
  using um_ukca_init_mod::saa;
  using um_ukca_init_mod::waa;
  using um_ukca_init_mod::n_solcyc_ts;
  using um_ukca_init_mod::solcyc_av;
  using um_ukca_init_mod::solcyc_quanta;
  using um_ukca_init_mod::solcyc_ts;
  using um_ukca_init_mod::solcyc_spec;
  using um_ukca_init_mod::jind;
  using um_ukca_init_mod::jlabel;
  using um_ukca_init_mod::ratj_jfacta;
  using um_ukca_init_mod::jfacta;
  using um_ukca_init_mod::titlej;
  using um_ukca_init_mod::photol_fldnames_scalar_real;
  using um_ukca_init_mod::photol_fldnames_flat_integer;
  using um_ukca_init_mod::photol_fldnames_flat_real;
  using um_ukca_init_mod::photol_fldnames_fullht_real;
  using um_ukca_init_mod::photol_fldnames_fullht0_real;
  using um_ukca_init_mod::photol_fldnames_fullhtphot_real;
  using um_ukca_init_mod::n_phot_flds_req;
  std::string adjusted_fname;
  [[maybe_unused]] int ukca_errcode = uninit_value<int>();
  std::string ukca_errmsg;
  std::string ukca_errproc;
  if ((chem_scheme == chem_scheme_strattrop)) {
    l_ukca_photolysis = true;
    i_tmp_ukca_chem = ukca_chem_strattrop;
    l_ukca_set_trace_gases = true;
    l_chem_environ_gas_scalars = true;
    l_ukca_prescribech4 = true;
    l_ukca_ro2_perm = l_ukca_ro2_ntp;
    { const auto _c1 = top_bdy_opt;
    if (_c1 == top_bdy_opt_no_overwrt) {
      i_ukca_top_boundary_opt = i_no_overwrt;
    }
    else if (_c1 == top_bdy_opt_overwrt_top_two_lev) {
      i_ukca_top_boundary_opt = i_overwrt_top_two_lev;
    }
    else if (_c1 == top_bdy_opt_overwrt_only_top_lev) {
      i_ukca_top_boundary_opt = i_overwrt_only_top_lev;
    }
    else if (_c1 == top_bdy_opt_overwrt_co_no_o3_top) {
      i_ukca_top_boundary_opt = i_overwrt_co_no_o3_top;
    }
    else if (_c1 == top_bdy_opt_overwrt_co_no_o3_h2o_top) {
      i_ukca_top_boundary_opt = i_overwrt_co_no_o3_h2o_top;
    }
    else {
    }
    }
  } else if (((chem_scheme == chem_scheme_offline_ox) || (chem_scheme == chem_scheme_strat_test))) {
    i_tmp_ukca_chem = ukca_chem_offline;
  } else {
    throw std::runtime_error("um_ukca_init_ukca_init: lines 942-943 not ported (not run in the BOMEX reference)");
  }
  if (((aerosol == aerosol_um) && (glomap_mode == glomap_mode_ukca))) {
    l_ukca_chem_aero = true;
    l_ukca_mode = true;
    { const auto _c1 = mode_setup;
    if (_c1 == mode_setup_subcocssdu_7mode) {
      i_mode_setup_local = ukca_i_sussbcocdu_7mode;
    }
    else if (_c1 == mode_setup_duonly_2mode) {
      i_mode_setup_local = ukca_i_du_2mode;
    }
    else {
    }
    }
  }
  if ((easyaerosol_cdnc || ((microphysics_casim && (casim_activation == casim_activation_arg))))) {
    i_tmp_ukca_activation_scheme = ukca_activation_off;
  } else {
    i_tmp_ukca_activation_scheme = ukca_activation_arg;
  }
  if (((chem_scheme == chem_scheme_strattrop) || (chem_scheme == chem_scheme_strat_test))) {
    l_use_gridbox_mass = true;
    l_use_gridbox_volume = true;
  }
  if (l_ukca_linox_scaling) {
    linox_scale_in = lightnox_scale_fac;
  } else {
    linox_scale_in = 1.0;
  }
  i_ukca_mode_seg_size = 4;
  if ((ukca_mode_seg_size != imdi)) {
    i_ukca_mode_seg_size = ukca_mode_seg_size;
  }
  ukca_setup(ukca_errcode, &row_length, &rows, &model_levels, &bl_levels, cm_tmp(nlev_ent_tr_mix), &ntype, &npft, &i_brd_leaf, nullptr, nullptr, nullptr, &i_ndl_leaf, nullptr, nullptr, &i_c3_grass, nullptr, nullptr, &i_c4_grass, nullptr, nullptr, &i_shrub, nullptr, nullptr, &i_urban, &i_lake, &i_soil, &i_ice, nullptr, &i_tmp_ukca_chem, cm_tmp(trop_level_for_diags), nullptr, nullptr, nullptr, &i_ukca_chem_version, cm_tmp(45), &i_chem_timestep, &i_chem_timestep_halvings, nullptr, nullptr, &i_ukca_quasinewton_start, &i_ukca_quasinewton_end, nullptr, nullptr, nullptr, nullptr, &i_ukca_top_boundary_opt, nullptr, nullptr, cm_tmp(i_liss_merlivat), &i_ukca_light_param, &i_ukca_scenario, cm_tmp(2), nullptr, cm_tmp(15), &i_ukca_mode_seg_size, &i_mode_setup_local, nullptr, cm_tmp(i_mode_nucscav), &i_tmp_ukca_activation_scheme, cm_tmp(20), cm_tmp(i_ukca_bc_tuned), &i_photol_scheme, cm_tmp(photol_off), cm_tmp(photol_strat_only), cm_tmp(photol_2d), cm_tmp(photol_fastjx), &dzsoil_layer1, &timestep, nullptr, nullptr, cm_tmp(2.0), cm_tmp(1.0), nullptr, nullptr, cm_tmp(2.5), nullptr, &sea_salt_ems_scaling, &marine_pom_ems_scaling, &linox_scale_in, nullptr, cm_tmp(37.5), nullptr, nullptr, cm_tmp(0.25), cm_tmp(2.0), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(rmol), cm_tmp(tfs), cm_tmp(rho_water), cm_tmp(rhosea), cm_tmp(latent_heat_cw), cm_tmp(avogadro), cm_tmp(boltzmann), cm_tmp(rho_so4), nullptr, cm_tmp(lg(l_ukca_chem_aero)), cm_tmp(lg(l_ukca_mode)), cm_tmp(lg(true)), cm_tmp(lg(l_ukca_ageair)), nullptr, nullptr, cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(true)), cm_tmp(lg(l_ukca_asad_full)), nullptr, cm_tmp(lg(true)), cm_tmp(lg(false)), cm_tmp(lg(false)), cm_tmp(lg(true)), nullptr, cm_tmp(lg(l_ukca_quasinewton)), nullptr, cm_tmp(lg(l_ukca_ro2_ntp)), cm_tmp(lg(l_ukca_ro2_perm)), nullptr, cm_tmp(lg(true)), cm_tmp(lg(false)), nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(l_ukca_photolysis)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(true)), cm_tmp(lg(false)), cm_tmp(lg(l_ukca_linox_scaling)), cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(l_param_conv)), cm_tmp(lg(true)), nullptr, cm_tmp(lg(l_chem_environ_gas_scalars)), nullptr, cm_tmp(lg(l_ukca_prescribech4)), nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(l_use_gridbox_volume)), cm_tmp(lg(l_use_gridbox_mass)), cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(false)), cm_tmp(lg(true)), cm_tmp(lg(false)), nullptr, nullptr, cm_tmp(lg((!(l_ukca_plume_scav)))), nullptr, cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), cm_tmp(lg(true)), nullptr, nullptr, nullptr, cm_tmp(lg(ukca_scale_sea_salt_ems)), cm_tmp(lg(ukca_scale_marine_pom_ems)), nullptr, nullptr, cm_tmp(lg(true)), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, cm_tmp(lg(true)), nullptr, nullptr, nullptr, cm_tmp(lg(l_dust_mp_ageing)), cm_tmp(lg(false)), nullptr, &uk_procedure_token  /* procedure bl_tracer_mix */, &uk_procedure_token  /* procedure photol_calc_ozonecol */, nullptr, nullptr, &ukca_errmsg, &ukca_errproc);
  if ((ukca_errcode != 0)) {
    throw std::runtime_error("um_ukca_init_ukca_init: lines 1128-1131 not ported (not run in the BOMEX reference)");
  }
  set_ukca_field_lists();
  if ((l_ukca_plume_scav || ((microphysics_casim && (casim_activation == casim_activation_arg))))) {
    n = tracer_names.size();
    nm_spec_active = A1<std::string>(1, n);
    { const int _e2 = n;
    for (i = 1; i <= _e2; ++i) {
      nm_spec_active(i) = fsubstr(tracer_names(i), 1, nmspec_len);
    } }
    ukca_set_conv_indices();
    tracer_info.i_ukca_first = 1;
    tracer_info.i_ukca_last = n;
  }
  ukca_emiss_init();
  if ((l_ukca_photolysis && (((chem_scheme == chem_scheme_strattrop) || (chem_scheme == chem_scheme_strat_test))))) {
    ukca_get_photol_reaction_data(ratj_data, ratj_varnames, &ratj_jfacta);
    n_phot_spc = ratj_varnames.size();
    if ((photol_scheme == photol_scheme_prescribed)) {
      throw std::runtime_error("um_ukca_init_ukca_init: lines 1167-1172 not ported (not run in the BOMEX reference)");
    } else if ((photol_scheme == photol_scheme_fastjx)) {
      allocate_fastjx_filevars();
      adjusted_fname = " ";
      if ((!jlabel.allocated())) jlabel = A1<std::string>(1, n_phot_spc);
      for (int _i4 = jlabel.lb(1); _i4 <= jlabel.ub(1); ++_i4)
        jlabel(_i4) = "";
      if ((!jfacta.allocated())) jfacta = A1<double>(1, n_phot_spc);
      for (int _i5 = jfacta.lb(1); _i5 <= jfacta.ub(1); ++_i5)
        jfacta(_i5) = 0.0;
      if ((!jind.allocated())) jind = A1<int>(1, n_phot_spc);
      for (int _i6 = jind.lb(1); _i6 <= jind.ub(1); ++_i6)
        jind(_i6) = 0;
      { const int _e7 = n_phot_spc;
      for (i = 1; i <= _e7; ++i) {
        jfacta(i) = (ratj_jfacta(i) / 100.0e0);
        adjusted_fname = ftrim(std::string(fadjustl(std::string(ratj_varnames(i)))));
        jlabel(i) = fsubstr(adjusted_fname, 1, photol_jlabel_len);
      } }
      fastjx_inphot(photol_max_miesets, photol_n_solcyc_av, photol_sw_band_aer, photol_sw_phases, photol_max_wvl, photol_wvl_intervals, photol_max_crossec, photol_num_tvals, n_phot_spc, njval, nw1, nw2, ptr(fl), ptr(q1d), ptr(qo2), ptr(qo3), ptr(qqq), ptr(qrayl), ptr(tqq), ptr(wl), ptr(titlej), ptr(jlabel), ptr(jfacta), ptr(jind), jtaumx, naa, atau, atau0, ptr(daa), ptr(paa), ptr(qaa), ptr(raa), ptr(saa), ptr(waa), n_solcyc_ts, ptr(solcyc_av), ptr(solcyc_quanta), ptr(solcyc_ts), ptr(solcyc_spec));
    }
    { const auto _c8 = photol_scheme;
    if (_c8 == photol_scheme_fastjx) {
      i_photol_scheme = photol_fastjx;
    }
    else {
      i_photol_scheme = photol_off;
    }
    }
    if ((photol_scheme != photol_scheme_off)) {
      photol_setup(i_photol_scheme, ukca_errcode, cm_tmp(static_cast<int>(chem_timestep)), &fastjx_mode, &fastjx_numwavel, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &number_of_layers, nullptr, cm_tmp(photol_err_return), &n_phot_spc, &njval, &nw1, &nw2, &jtaumx, &naa, &n_solcyc_ts, &jind, cm_tmp(lg(false)), cm_tmp(lg(((cloud_scheme == scheme_pc2)))), cm_tmp(lg(true)), nullptr, nullptr, nullptr, cm_tmp(lg(false)), cm_tmp(lg(((chem_scheme == chem_scheme_strattrop)))), cm_tmp(static_cast<double>(fastjx_prescutoff)), &timestep, &atau, &atau0, &fl, &q1d, &qo2, &qo3, &qqq, &qrayl, &tqq, &wl, &jfacta, &daa, &paa, &qaa, &raa, &saa, &waa, &solcyc_av, &solcyc_quanta, &solcyc_ts, &solcyc_spec, &jlabel, &titlej, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &ukca_errmsg, &ukca_errproc);
      if ((ukca_errcode != 0)) {
        throw std::runtime_error("um_ukca_init_ukca_init: lines 1278-1280 not ported (not run in the BOMEX reference)");
      }
      n_phot_flds_req = 0;
      photol_get_environ_varlist(ukca_errcode, &photol_fldnames_scalar_real, &photol_fldnames_flat_integer, &photol_fldnames_flat_real, &photol_fldnames_fullht_real, &photol_fldnames_fullht0_real, &photol_fldnames_fullhtphot_real, &ukca_errmsg, &ukca_errproc);
      if ((ukca_errcode > 0)) {
        throw std::runtime_error("um_ukca_init_ukca_init: lines 1294-1296 not ported (not run in the BOMEX reference)");
      }
      n_phot_flds_req = (((((photol_fldnames_scalar_real.size() + photol_fldnames_flat_integer.size()) + photol_fldnames_flat_real.size()) + photol_fldnames_fullht_real.size()) + photol_fldnames_fullht0_real.size()) + photol_fldnames_fullhtphot_real.size());
    }
    if ((photol_scheme == photol_scheme_fastjx)) deallocate_fastjx_filevars();
  }
  if ([&]() { for (int _i3 = env_names_fullht_real.lb(1); _i3 <= env_names_fullht_real.ub(1); ++_i3) if ((fstreq(std::string(env_names_fullht_real(_i3)), std::string(fldname_autoconv)))) return true; return false; }()) l_praut_diag = true;
  if ([&]() { for (int _i4 = env_names_fullht_real.lb(1); _i4 <= env_names_fullht_real.ub(1); ++_i4) if ((fstreq(std::string(env_names_fullht_real(_i4)), std::string(fldname_accretion)))) return true; return false; }()) l_pracw_diag = true;
  if ([&]() { for (int _i5 = env_names_fullht_real.lb(1); _i5 <= env_names_fullht_real.ub(1); ++_i5) if ((fstreq(std::string(env_names_fullht_real(_i5)), std::string(fldname_rim_cry)))) return true; return false; }()) l_piacw_diag = true;
  if ([&]() { for (int _i6 = env_names_fullht_real.lb(1); _i6 <= env_names_fullht_real.ub(1); ++_i6) if ((fstreq(std::string(env_names_fullht_real(_i6)), std::string(fldname_rim_agg)))) return true; return false; }()) l_psacw_diag = true;
  if ([&]() { for (int _i7 = env_names_bllev_real.lb(1); _i7 <= env_names_bllev_real.ub(1); ++_i7) if ((fstreq(std::string(env_names_bllev_real(_i7)), std::string(fldname_bl_tke)))) return true; return false; }()) bl_diag.l_request_tke = true;
}

// set_ukca_field_lists (um_ukca_init_mod.f90 lines 1571-1835)
void set_ukca_field_lists() {
  using nlsizes_namelist_mod::tr_ukca;
  using um_ukca_init_mod::n_slots;
  using um_ukca_init_mod::tracer_names;
  using um_ukca_init_mod::ntp_names;
  using um_ukca_init_mod::env_names_scalar_real;
  using um_ukca_init_mod::env_names_flat_integer;
  using um_ukca_init_mod::env_names_flat_real;
  using um_ukca_init_mod::env_names_flat_logical;
  using um_ukca_init_mod::env_names_flatpft_real;
  using um_ukca_init_mod::env_names_fullht_real;
  using um_ukca_init_mod::env_names_fullht0_real;
  using um_ukca_init_mod::env_names_fullhtp1_real;
  using um_ukca_init_mod::env_names_bllev_real;
  using um_ukca_init_mod::env_names_entlev_real;
  using um_ukca_init_mod::env_names_land_real;
  using um_ukca_init_mod::env_names_landtile_real;
  using um_ukca_init_mod::env_names_landtile_logical;
  using um_ukca_init_mod::env_names_landpft_real;
  using um_ukca_init_mod::env_names_fullhtphot_real;
  using um_ukca_init_mod::emiss_names;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int n_tot = uninit_value<int>();
  [[maybe_unused]] int ukca_errcode = uninit_value<int>();
  std::string ukca_errmsg;
  std::string ukca_errproc;
  ukca_get_tracer_varlist(tracer_names, ukca_errcode, &ukca_errmsg, &ukca_errproc);
  if ((ukca_errcode != 0)) {
    throw std::runtime_error("set_ukca_field_lists: lines 1593-1596 not ported (not run in the BOMEX reference)");
  }
  tr_ukca = tracer_names.size();
  { const int _e1 = tracer_names.size();
  for (i = 1; i <= _e1; ++i) {
  } }
  ukca_get_ntp_varlist(ntp_names, ukca_errcode, &ukca_errmsg, &ukca_errproc);
  if ((ukca_errcode != 0)) {
    throw std::runtime_error("set_ukca_field_lists: lines 1614-1617 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = ntp_names.size();
  for (i = 1; i <= _e2; ++i) {
  } }
  ukca_get_envgroup_varlists(ukca_errcode, &env_names_scalar_real, &env_names_flat_integer, &env_names_flat_real, &env_names_flat_logical, &env_names_flatpft_real, &env_names_fullht_real, &env_names_fullht0_real, &env_names_fullhtp1_real, &env_names_bllev_real, &env_names_entlev_real, &env_names_land_real, &env_names_landtile_real, &env_names_landtile_logical, &env_names_landpft_real, &env_names_fullhtphot_real, &ukca_errmsg, &ukca_errproc);
  if ((ukca_errcode != 0)) {
    throw std::runtime_error("set_ukca_field_lists: lines 1652-1655 not ported (not run in the BOMEX reference)");
  }
  n_tot = 0;
  n = env_names_scalar_real.size();
  { const int _e3 = n;
  for (i = 1; i <= _e3; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_flat_integer.size();
  { const int _e4 = n;
  for (i = 1; i <= _e4; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_flat_real.size();
  { const int _e5 = n;
  for (i = 1; i <= _e5; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_flat_logical.size();
  { const int _e6 = n;
  for (i = 1; i <= _e6; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_flatpft_real.size();
  { const int _e7 = n;
  for (i = 1; i <= _e7; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_fullht_real.size();
  { const int _e8 = n;
  for (i = 1; i <= _e8; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_fullht0_real.size();
  { const int _e9 = n;
  for (i = 1; i <= _e9; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_fullhtp1_real.size();
  { const int _e10 = n;
  for (i = 1; i <= _e10; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_bllev_real.size();
  { const int _e11 = n;
  for (i = 1; i <= _e11; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_entlev_real.size();
  { const int _e12 = n;
  for (i = 1; i <= _e12; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_land_real.size();
  { const int _e13 = n;
  for (i = 1; i <= _e13; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_landtile_real.size();
  { const int _e14 = n;
  for (i = 1; i <= _e14; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_landtile_logical.size();
  { const int _e15 = n;
  for (i = 1; i <= _e15; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_landpft_real.size();
  { const int _e16 = n;
  for (i = 1; i <= _e16; ++i) {
  } }
  n_tot = (n_tot + n);
  n = env_names_fullhtphot_real.size();
  { const int _e17 = n;
  for (i = 1; i <= _e17; ++i) {
  } }
  n_tot = (n_tot + n);
  ukca_get_emission_varlist(emiss_names, n_slots, ukca_errcode, &ukca_errmsg, &ukca_errproc);
  if ((ukca_errcode != 0)) {
    throw std::runtime_error("set_ukca_field_lists: lines 1822-1825 not ported (not run in the BOMEX reference)");
  }
  { const int _e18 = emiss_names.size();
  for (i = 1; i <= _e18; ++i) {
  } }
}

// ukca_emiss_init (um_ukca_init_mod.f90 lines 1330-1567)
void ukca_emiss_init() {
  using aerosol_config_mod::emissions;
  using aerosol_config_mod::emissions_gc3;
  using aerosol_config_mod::emissions_gc5;
  using um_ukca_init_mod::n_emiss_slots;
  using um_ukca_init_mod::n_slots;
  using um_ukca_init_mod::emiss_names;
  using um_ukca_init_mod::emiss_names_flat;
  using um_ukca_init_mod::emiss_names_fullht;
  const int num_tot = 23;
  const std::string emiss_units = "kg m-2 s-1";
  [[maybe_unused]] int num_2d = uninit_value<int>();
  [[maybe_unused]] int num_3d = uninit_value<int>();
  std::string long_name;
  [[maybe_unused]] int emiss_id = uninit_value<int>();
  [[maybe_unused]] int n_emissions = uninit_value<int>();
  [[maybe_unused]] int n2d = uninit_value<int>();
  [[maybe_unused]] int n3d = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A1<int> anc_per_emiss(1, num_tot);
  [[maybe_unused]] lg l_three_dim = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_found = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int low_lev = uninit_value<int>();
  [[maybe_unused]] int hi_lev = uninit_value<int>();
  std::string vert_fact;
  [[maybe_unused]] A1<std::string> tmp_names;
  std::string field_varname;
  static A2<std::string> emname_map(1, num_tot, 1, 2, std::string()); static const bool emname_map_data = [&]() { emname_map(1, (1) + 0) = std::string("C2H6"); emname_map(1, (1) + 1) = std::string("C2H6 surf emissions"); emname_map(2, (1) + 0) = std::string("C3H8"); emname_map(2, (1) + 1) = std::string("C3H8 surf emissions"); emname_map(3, (1) + 0) = std::string("C5H8"); emname_map(3, (1) + 1) = std::string("Biogenic C5H8 surf emissions"); emname_map(4, (1) + 0) = std::string("CH4"); emname_map(4, (1) + 1) = std::string("CH4 surf emissions"); emname_map(5, (1) + 0) = std::string("CO"); emname_map(5, (1) + 1) = std::string("CO surf emissions"); emname_map(6, (1) + 0) = std::string("HCHO"); emname_map(6, (1) + 1) = std::string("HCHO surf emissions"); emname_map(7, (1) + 0) = std::string("Me2CO"); emname_map(7, (1) + 1) = std::string("Me2CO surf emissions"); emname_map(8, (1) + 0) = std::string("MeCHO"); emname_map(8, (1) + 1) = std::string("MeCHO surf emissions"); emname_map(9, (1) + 0) = std::string("MeOH"); emname_map(9, (1) + 1) = std::string("Biogenic surface methanol (CH3OH) emissions"); emname_map(10, (1) + 0) = std::string("NH3"); emname_map(10, (1) + 1) = std::string("NH3 surf emissions"); emname_map(11, (1) + 0) = std::string("NO"); emname_map(11, (1) + 1) = std::string("NOx surf emissions"); emname_map(12, (1) + 0) = std::string("BC_biofuel"); emname_map(12, (1) + 1) = std::string("BC biofuel surf emissions"); emname_map(13, (1) + 0) = std::string("BC_fossil"); emname_map(13, (1) + 1) = std::string("BC fossil fuel surf emissions"); emname_map(14, (1) + 0) = std::string("DMS"); emname_map(14, (1) + 1) = std::string("DMS emissions expressed as sulfur"); emname_map(15, (1) + 0) = std::string("Monoterp"); emname_map(15, (1) + 1) = std::string("Monoterpene surf emissions expressed as carbon"); emname_map(16, (1) + 0) = std::string("OM_biofuel"); emname_map(16, (1) + 1) = std::string("OC biofuel surf emissions expressed as carbon"); emname_map(17, (1) + 0) = std::string("OM_fossil"); emname_map(17, (1) + 1) = std::string("OC fossil fuel surf emissions expressed as carbon"); emname_map(18, (1) + 0) = std::string("SO2_high"); emname_map(18, (1) + 1) = std::string("SO2 high level emissions expressed as sulfur"); emname_map(19, (1) + 0) = std::string("SO2_low"); emname_map(19, (1) + 1) = std::string("SO2 low level emissions"); emname_map(20, (1) + 0) = std::string("BC_biomass"); emname_map(20, (1) + 1) = std::string("BC biomass emissions"); emname_map(21, (1) + 0) = std::string("OM_biomass"); emname_map(21, (1) + 1) = std::string("OC biomass emissions expressed as carbon"); emname_map(22, (1) + 0) = std::string("NO_aircrft"); emname_map(22, (1) + 1) = std::string("NOx aircraft emissions"); emname_map(23, (1) + 0) = std::string("SO2_nat"); emname_map(23, (1) + 1) = std::string("SO2 natural emissions"); return true; }(); (void)emname_map_data;
  n_emissions = emiss_names.size();
  for (int _i1 = 1; _i1 <= num_tot; ++_i1)
    anc_per_emiss(_i1) = 1;
  if ((emissions == emissions_gc3)) {
    num_2d = 19;
    num_3d = 4;
    emname_map(19, 2) = (std::string(ftrim(std::string(emname_map(19, 2)))) + std::string(" expressed as sulfur"));
    emname_map(23, 2) = (std::string(ftrim(std::string(emname_map(23, 2)))) + std::string(" expressed as sulfur"));
  } else if ((emissions == emissions_gc5)) {
    num_2d = 21;
    num_3d = 2;
    anc_per_emiss(20) = 2;
    anc_per_emiss(21) = 2;
  }
  if ((n_emissions > ((num_2d + num_3d)))) {
    throw std::runtime_error("ukca_emiss_init: lines 1422-1425 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = n_emissions;
  for (i = 1; i <= _e2; ++i) {
    l_found = false;
    { const int _e3 = ((num_tot) - (1) + 1);
    for (j = 1; j <= _e3; ++j) {
      if ((fstreq(std::string(emiss_names(i)), std::string(emname_map(j, 1))))) l_found = true;
    } }
    if ((!l_found)) {
      throw std::runtime_error("ukca_emiss_init: lines 1435-1438 not ported (not run in the BOMEX reference)");
    }
  } }
  n_emiss_slots = 0;
  { const int _e4 = n_emissions;
  for (i = 1; i <= _e4; ++i) {
    { const int _e5 = (num_2d + num_3d);
    for (j = 1; j <= _e5; ++j) {
      if ((fstreq(std::string(emiss_names(i)), std::string(emname_map(j, 1))))) {
        n_emiss_slots = (n_emiss_slots + (n_slots(i) * anc_per_emiss(j)));
      }
    } }
  } }
  tmp_names = A1<std::string>(1, [&]() { int _sum7 = 0; for (int _i6 = 1; _i6 <= num_2d; ++_i6)  _sum7 += (anc_per_emiss(_i6)); return _sum7; }());
  n2d = 0;
  { const int _e8 = n_emissions;
  for (i = 1; i <= _e8; ++i) {
    { const int _e9 = num_2d;
    for (j = 1; j <= _e9; ++j) {
      if ((fstreq(std::string(emiss_names(i)), std::string(emname_map(j, 1))))) {
        { const int _e10 = anc_per_emiss(j);
        for (k = 1; k <= _e10; ++k) {
          long_name = emname_map(j, 2);
          l_three_dim = false;
          vert_fact = "surface";
          low_lev = 1;
          hi_lev = 1;
          n2d = (n2d + 1);
          field_varname = (std::string("emissions_") + std::string(emiss_names(i)));
          if ((fstreq(std::string(emiss_names(i)), std::string("SO2_high")))) {
            vert_fact = "high_level";
            low_lev = 8;
            hi_lev = 8;
          }
          if ((anc_per_emiss(j) > 1)) {
            if ((k == 1)) {
              vert_fact = "high_level";
              low_lev = 1;
              hi_lev = 20;
              field_varname = (std::string(ftrim(std::string(field_varname))) + std::string("_high"));
              long_name = (std::string(ftrim(std::string(long_name))) + std::string(" high level"));
            } else {
              field_varname = (std::string(ftrim(std::string(field_varname))) + std::string("_low"));
              long_name = (std::string(ftrim(std::string(long_name))) + std::string(" low level"));
            }
          }
          tmp_names(n2d) = field_varname;
          ukca_register_emission(n_emiss_slots, std::string(field_varname), std::string(emiss_names(i)), std::string(emiss_units), l_three_dim, emiss_id, nullptr, nullptr, &long_name, &vert_fact, &low_lev, &hi_lev, nullptr, nullptr);
          if ((emiss_id != static_cast<int>(n2d))) {
            throw std::runtime_error("ukca_emiss_init: lines 1505-1508 not ported (not run in the BOMEX reference)");
          }
        } }
      }
    } }
  } }
  emiss_names_flat = A1<std::string>(1, n2d);
  { const int _e11 = n2d;
  for (i = 1; i <= _e11; ++i) {
    emiss_names_flat(i) = tmp_names(i);
  } }
  tmp_names = decltype(tmp_names)();
  l_three_dim = true;
  vert_fact = "all_levels";
  tmp_names = A1<std::string>(1, num_3d);
  n3d = 0;
  { const int _e12 = n_emissions;
  for (i = 1; i <= _e12; ++i) {
    { const int _e13 = ((num_tot) - (1) + 1);
    for (j = (num_2d + 1); j <= _e13; ++j) {
      if ((fstreq(std::string(emiss_names(i)), std::string(emname_map(j, 1))))) {
        long_name = emname_map(j, 2);
        field_varname = (std::string("emissions_") + std::string(emiss_names(i)));
        n3d = (n3d + 1);
        tmp_names(n3d) = field_varname;
        ukca_register_emission(n_emiss_slots, std::string(field_varname), std::string(emiss_names(i)), std::string(emiss_units), l_three_dim, emiss_id, nullptr, nullptr, &long_name, &vert_fact, nullptr, nullptr, nullptr, nullptr);
        if ((emiss_id != static_cast<int>((n3d + n2d)))) {
          throw std::runtime_error("ukca_emiss_init: lines 1545-1548 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  } }
  emiss_names_fullht = A1<std::string>(1, n3d);
  { const int _e14 = n3d;
  for (i = 1; i <= _e14; ++i) {
    emiss_names_fullht(i) = tmp_names(i);
  } }
  tmp_names = decltype(tmp_names)();
}

// allocate_fastjx_filevars (um_ukca_init_mod.f90 lines 2130-2166)
void allocate_fastjx_filevars() {
  const auto& photol_max_miesets = fastjx_data::a_;
  const auto& photol_n_solcyc_av = fastjx_data::n_solcyc_av;
  const auto& photol_sw_band_aer = fastjx_data::sw_band_aer;
  const auto& photol_sw_phases = fastjx_data::sw_phases;
  const auto& photol_max_wvl = fastjx_data::wx_;
  const auto& photol_max_crossec = fastjx_data::x_;
  const auto& photol_wvl_intervals = ukca_parpho_mod::jpwav;
  const auto& photol_num_tvals = ukca_parpho_mod::jptem;
  using um_ukca_init_mod::fl;
  using um_ukca_init_mod::q1d;
  using um_ukca_init_mod::qo2;
  using um_ukca_init_mod::qo3;
  using um_ukca_init_mod::qqq;
  using um_ukca_init_mod::qrayl;
  using um_ukca_init_mod::tqq;
  using um_ukca_init_mod::wl;
  using um_ukca_init_mod::daa;
  using um_ukca_init_mod::paa;
  using um_ukca_init_mod::qaa;
  using um_ukca_init_mod::raa;
  using um_ukca_init_mod::saa;
  using um_ukca_init_mod::waa;
  using um_ukca_init_mod::n_solcyc_ts;
  using um_ukca_init_mod::solcyc_av;
  using um_ukca_init_mod::solcyc_quanta;
  using um_ukca_init_mod::solcyc_ts;
  using um_ukca_init_mod::solcyc_spec;
  using um_ukca_init_mod::titlej;
  deallocate_fastjx_filevars();
  fl = A1<double>(1, photol_max_wvl);
  q1d = A2<double>(1, photol_max_wvl, 1, photol_num_tvals);
  qo2 = A2<double>(1, photol_max_wvl, 1, photol_num_tvals);
  qo3 = A2<double>(1, photol_max_wvl, 1, photol_num_tvals);
  qqq = A3<double>(1, photol_max_wvl, 1, 2, 1, photol_max_crossec);
  qrayl = A1<double>(1, (photol_max_wvl + 1));
  tqq = A2<double>(1, photol_num_tvals, 1, photol_max_crossec);
  wl = A1<double>(1, photol_max_wvl);
  daa = A1<double>(1, photol_max_miesets);
  paa = A3<double>(1, photol_sw_phases, 1, photol_sw_band_aer, 1, photol_max_miesets);
  qaa = A2<double>(1, photol_sw_band_aer, 1, photol_max_miesets);
  raa = A1<double>(1, photol_max_miesets);
  saa = A2<double>(1, photol_sw_band_aer, 1, photol_max_miesets);
  waa = A2<double>(1, photol_sw_band_aer, 1, photol_max_miesets);
  solcyc_av = A1<double>(1, photol_n_solcyc_av);
  solcyc_quanta = A1<double>(1, photol_wvl_intervals);
  solcyc_spec = A1<double>(1, photol_max_wvl);
  solcyc_ts = A1<double>(1, n_solcyc_ts);
  titlej = A1<std::string>(1, photol_max_crossec);
  return;
}

// deallocate_fastjx_filevars (um_ukca_init_mod.f90 lines 2168-2204)
void deallocate_fastjx_filevars() {
  using um_ukca_init_mod::fl;
  using um_ukca_init_mod::q1d;
  using um_ukca_init_mod::qo2;
  using um_ukca_init_mod::qo3;
  using um_ukca_init_mod::qqq;
  using um_ukca_init_mod::qrayl;
  using um_ukca_init_mod::tqq;
  using um_ukca_init_mod::wl;
  using um_ukca_init_mod::daa;
  using um_ukca_init_mod::paa;
  using um_ukca_init_mod::qaa;
  using um_ukca_init_mod::raa;
  using um_ukca_init_mod::saa;
  using um_ukca_init_mod::waa;
  using um_ukca_init_mod::solcyc_av;
  using um_ukca_init_mod::solcyc_quanta;
  using um_ukca_init_mod::solcyc_ts;
  using um_ukca_init_mod::solcyc_spec;
  using um_ukca_init_mod::jind;
  using um_ukca_init_mod::jlabel;
  using um_ukca_init_mod::jfacta;
  using um_ukca_init_mod::titlej;
  if (titlej.allocated()) titlej = decltype(titlej)();
  if (solcyc_ts.allocated()) solcyc_ts = decltype(solcyc_ts)();
  if (solcyc_spec.allocated()) solcyc_spec = decltype(solcyc_spec)();
  if (solcyc_quanta.allocated()) solcyc_quanta = decltype(solcyc_quanta)();
  if (solcyc_av.allocated()) solcyc_av = decltype(solcyc_av)();
  if (waa.allocated()) waa = decltype(waa)();
  if (saa.allocated()) saa = decltype(saa)();
  if (raa.allocated()) raa = decltype(raa)();
  if (qaa.allocated()) qaa = decltype(qaa)();
  if (paa.allocated()) paa = decltype(paa)();
  if (daa.allocated()) daa = decltype(daa)();
  if (jlabel.allocated()) jlabel = decltype(jlabel)();
  if (jind.allocated()) jind = decltype(jind)();
  if (jfacta.allocated()) jfacta = decltype(jfacta)();
  if (wl.allocated()) wl = decltype(wl)();
  if (tqq.allocated()) tqq = decltype(tqq)();
  if (qrayl.allocated()) qrayl = decltype(qrayl)();
  if (qqq.allocated()) qqq = decltype(qqq)();
  if (qo3.allocated()) qo3 = decltype(qo3)();
  if (qo2.allocated()) qo2 = decltype(qo2)();
  if (q1d.allocated()) q1d = decltype(q1d)();
  if (fl.allocated()) fl = decltype(fl)();
  return;
}

}  // namespace lfric::physics::uk
