// um_ukca_init_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/um_ukca_init_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/aerosol_config_mod.hpp"
#include "physics/ukca/modules/chemistry_config_mod.hpp"
#include "physics/ukca/modules/constants_mod.hpp"
#include "physics/um/modules/mphys_diags_mod.hpp"
#include "physics/um/modules/bl_diags_mod.hpp"
#include "physics/ukca/modules/ukca_nmspec_mod.hpp"
#include "physics/um/modules/ukca_option_mod.hpp"
#include "physics/ukca/modules/ukca_scavenging_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/um_ukca_init_mod.hpp"
#include "physics/um/modules/nlsizes_namelist_mod.hpp"
#include "physics/ukca/gen/ukca_setup_mod.hpp"
#include "physics/ukca/gen/ukca_scavenging_mod.hpp"
#include "physics/ukca/gen/ukca_tracers_mod.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/ukca_environment_req_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_api_mod.hpp"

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

}  // namespace lfric::physics::uk
