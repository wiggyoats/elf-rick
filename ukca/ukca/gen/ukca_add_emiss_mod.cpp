// ukca_add_emiss_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_add_emiss_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/asad_chem_flux_diags.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/modules/ukca_setup_indices.hpp"
#include "physics/ukca/modules/ukca_emiss_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_mode_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_day_of_week_mod.hpp"
#include "physics/ukca/gen/get_molmass_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_emiss_factors.hpp"
#include "physics/ukca/gen/trsrce-trsrce2a.hpp"
#include "physics/ukca/gen/lfric_ukca_callback_mod.hpp"

namespace lfric::physics::uk {

// ukca_add_emiss (ukca_add_emiss_mod.f90 lines 61-1170)
void ukca_add_emiss(int row_length, int rows, int model_levels, int bl_levels, int n_tracers, int iyear, int imonth, int iday, int ihour, double timestep, double* longitude_p, double* r_theta_levels_p, double* r_rho_levels_p, double* rel_humid_frac_p, double* plumeria_height_p, double* p_theta_levels_p, double* t_theta_levels_p, double* theta_p, double* q_p, double* qcl_p, double* qcf_p, double* exner_rho_levels_p, double* rho_r2_p, int* kent_p, int* kent_dsc_p, double* rhokh_rdz_p, double* dtrdz_p, double* we_lim_p, double* t_frac_p, double* zrzi_p, double* we_lim_dsc_p, double* t_frac_dsc_p, double* zrzi_dsc_p, double* ml_depth_p, double* zhsc_p, double* z_half_p, double* surf_area_p, double* mass_p, double* tracers_p, int len_stashwork50, double* stashwork50_p) {
  using asad_mod::advt;
  using asad_mod::method;
  using asad_mod::jpctr;
  using asad_chem_flux_diags::l_asad_use_chem_diags;
  using asad_chem_flux_diags::l_asad_use_surf_ems;
  using asad_chem_flux_diags::l_asad_use_air_ems;
  using ukca_environment_fields_mod::atmospheric_ch4;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::int_method_nr;
  using ukca_config_specification_mod::bl_tracer_mix;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_defs_mod::n_use_emissions;
  using ukca_config_defs_mod::em_chem_spec;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::moment_number;
  using ukca_mode_setup::moment_mass;
  using ukca_mode_tracer_maps_mod::nmr_index;
  using ukca_mode_tracer_maps_mod::mmr_index;
  using ukca_setup_indices::msotwo;
  using ukca_setup_indices::mm_gas;
  using ukca_emiss_mod::num_em_flds;
  using ukca_emiss_mod::emissions;
  using ukca_emiss_mode_mod::aero_ems_species;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_normal;
  V2<double> longitude{longitude_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 0, (model_levels) - (0) + 1};
  V3<double> r_rho_levels{r_rho_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels)};
  V3<double> rel_humid_frac{rel_humid_frac_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V2<double> plumeria_height{plumeria_height_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> p_theta_levels{p_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> t_theta_levels{t_theta_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> theta{theta_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> q{q_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> qcl{qcl_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> qcf{qcf_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V3<double> exner_rho_levels{exner_rho_levels_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, ((model_levels + 1)) - (1) + 1};
  V3<double> rho_r2{rho_r2_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V2<int> kent{kent_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<int> kent_dsc{kent_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> rhokh_rdz{rhokh_rdz_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 2, (bl_levels) - (2) + 1};
  V3<double> dtrdz{dtrdz_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> we_lim{we_lim_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> t_frac{t_frac_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> zrzi{zrzi_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> we_lim_dsc{we_lim_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> t_frac_dsc{t_frac_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V3<double> zrzi_dsc{zrzi_dsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (ukca_config.nlev_ent_tr_mix) - (1) + 1};
  V2<double> ml_depth{ml_depth_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V2<double> zhsc{zhsc_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> z_half{z_half_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (bl_levels) - (1) + 1};
  V2<double> surf_area{surf_area_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1};
  V3<double> mass{mass_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1};
  V4<double> tracers{tracers_p, 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1, 1, (model_levels) - (1) + 1, 1, (n_tracers) - (1) + 1};
  V1<double> stashwork50{stashwork50_p, 1};
  const int surface_level = 1;
  const double small_number = 0.00001;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_ADD_EMISS";
  [[maybe_unused]] A3<double> u_rho_levels_plumeria(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> v_rho_levels_plumeria(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> geoph_on_theta_plumeria(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] static int inox = uninit_value<int>();
  [[maybe_unused]] static int iso2 = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int ilev = uninit_value<int>();
  [[maybe_unused]] int p = uninit_value<int>();
  [[maybe_unused]] int pp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] int iday_week = uninit_value<int>();
  [[maybe_unused]] int t_local = uninit_value<int>();
  [[maybe_unused]] static int num_hourly_profs = uninit_value<int>();
  [[maybe_unused]] A4<double> em_field(1, row_length, 1, rows, 1, model_levels, 1, n_tracers);
  [[maybe_unused]] A2<double> em_field_2d(1, row_length, 1, rows);
  [[maybe_unused]] static A1<double> molmass;
  [[maybe_unused]] static A1<double> lbc_molmass;
  [[maybe_unused]] double fdaily_scaling = uninit_value<double>();
  [[maybe_unused]] double aero_scaling = uninit_value<double>();
  [[maybe_unused]] A1<double> daily_scaling(1, 7);
  [[maybe_unused]] A1<double> hourly_scaling(0, 23);
  [[maybe_unused]] A2<double> hourly_scaling_2d(1, row_length, 1, rows);
  [[maybe_unused]] static A2<double> hourly_scaling_all;
  [[maybe_unused]] A3<double> hourly_scaling_all_2d;
  [[maybe_unused]] static A1<std::string> hourly_prof_name;
  [[maybe_unused]] static A1<std::string> field_name;
  [[maybe_unused]] A3<double> conv_aircraftems(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> tmp3dems;
  static lg firstcall = true;
  using ukca_config_defs_mod::n_boundary_vals;
  using ukca_config_defs_mod::lbc_mmr;
  using ukca_config_defs_mod::lbc_spec;
  std::string cmessage;
  std::string mapped_tracer;
  [[maybe_unused]] static A1<std::string> nm_tracer;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] int section = uninit_value<int>();
  [[maybe_unused]] int item = uninit_value<int>();
  component = glomap_variables.component.view();
  mm = glomap_variables.mm.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  for (int _i4 = 1; _i4 <= n_tracers; ++_i4)
    for (int _i3 = 1; _i3 <= model_levels; ++_i3)
      for (int _i2 = 1; _i2 <= rows; ++_i2)
        for (int _i1 = 1; _i1 <= row_length; ++_i1)
          em_field(_i1, _i2, _i3, _i4) = 0.0;
  for (int _i6 = 1; _i6 <= rows; ++_i6)
    for (int _i5 = 1; _i5 <= row_length; ++_i5)
      em_field_2d(_i5, _i6) = 0.0;
  for (int _i8 = 1; _i8 <= rows; ++_i8)
    for (int _i7 = 1; _i7 <= row_length; ++_i7)
      hourly_scaling_2d(_i7, _i8) = 0.0;
  if ((!ukca_config.l_cal360)) {
    iday_week = day_of_week(iday, imonth, iyear);
  }
  if (firstcall) {
    inox = (-99);
    iso2 = (-99);
    if (ukca_config.l_ukca_chem) {
      { const int _e9 = jpctr;
      for (k = 1; k <= _e9; ++k) {
        { const auto _c10 = advt(k);
        if (fstreq(std::string(_c10), std::string("NOx       "))) {
          inox = k;
        }
        else if (fstreq(std::string(_c10), std::string("NO        "))) {
          inox = k;
        }
        else if (fstreq(std::string(_c10), std::string("SO2       "))) {
          iso2 = k;
        }
        }
      } }
      if (((inox == (-99)) && (!((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be))))) {
        throw std::runtime_error("ukca_add_emiss: lines 330-332 not ported (not run in the BOMEX reference)");
      }
      if (((((ukca_config.l_ukca_aerchem || ukca_config.l_ukca_nr_aqchem) || ukca_config.l_ukca_offline_be)) && (iso2 == (-99)))) {
        throw std::runtime_error("ukca_add_emiss: lines 337-339 not ported (not run in the BOMEX reference)");
      }
    }
    nm_tracer = A1<std::string>(1, n_tracers);
    for (int _i11 = nm_tracer.lb(1); _i11 <= nm_tracer.ub(1); ++_i11)
      nm_tracer(_i11) = "XXXXXXXXXX";
    if ((jpctr > 0)) {
      for (int _i12 = 1; _i12 <= jpctr; ++_i12)
        nm_tracer(_i12) = advt(_i12);
    }
    if ((ukca_config.l_ukca_chem && (method == int_method_nr))) {
      if ([&]() { for (int _i13 = em_chem_spec.lb(1); _i13 <= em_chem_spec.ub(1); ++_i13) if ((fstreq(std::string(em_chem_spec(_i13)), std::string("NO_aircrft")))) return true; return false; }()) {
        molmass = A1<double>(1, (n_use_emissions - 1));
      } else {
        molmass = A1<double>(1, n_use_emissions);
      }
      for (int _i14 = molmass.lb(1); _i14 <= molmass.ub(1); ++_i14)
        molmass(_i14) = 0.0;
      { const int _e15 = molmass.size();
      for (k = 1; k <= _e15; ++k) {
        molmass(k) = get_molmass(std::string(em_chem_spec(k)));
      } }
      if ([&]() { for (int _i16 = molmass.lb(1); _i16 <= molmass.ub(1); ++_i16) if ((molmass(_i16) < small_number)) return true; return false; }()) {
        throw std::runtime_error("ukca_add_emiss: lines 371-385 not ported (not run in the BOMEX reference)");
      }
      if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_cristrat)) {
        lbc_molmass = A1<double>(1, n_boundary_vals);
        for (int _i17 = lbc_molmass.lb(1); _i17 <= lbc_molmass.ub(1); ++_i17)
          lbc_molmass(_i17) = 0.0;
        { const int _e18 = n_boundary_vals;
        for (k = 1; k <= _e18; ++k) {
          lbc_molmass(k) = get_molmass(std::string(lbc_spec(k)));
        } }
        n = 0;
        { const int _e19 = n_boundary_vals;
        for (k = 1; k <= _e19; ++k) {
          if ((lbc_molmass(k) < small_number)) {
            throw std::runtime_error("ukca_add_emiss: lines 410-414 not ported (not run in the BOMEX reference)");
          }
        } }
        if ((n > 0)) {
          throw std::runtime_error("ukca_add_emiss: lines 418-421 not ported (not run in the BOMEX reference)");
        }
      }
    }
    if ((printstatus > prstatus_normal)) {
      throw std::runtime_error("ukca_add_emiss: lines 428-456 not ported (not run in the BOMEX reference)");
    }
    num_hourly_profs = 1;
    { const int _e17 = num_em_flds;
    for (l = 2; l <= _e17; ++l) {
      if ((![&]() { for (int _i18 = 1; _i18 <= (l - 1); ++_i18) if ((fstreq(std::string(emissions(_i18).hourly_fact), std::string(emissions(l).hourly_fact)))) return true; return false; }())) {
        num_hourly_profs = (num_hourly_profs + 1);
      }
    } }
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_add_emiss")), nullptr, nullptr, nullptr, nullptr);
    hourly_prof_name = A1<std::string>(1, num_hourly_profs);
    field_name = A1<std::string>(1, num_hourly_profs);
    hourly_scaling_all = A2<double>(0, 23, 1, num_hourly_profs);
    for (int _i19 = hourly_prof_name.lb(1); _i19 <= hourly_prof_name.ub(1); ++_i19)
      hourly_prof_name(_i19) = "";
    for (int _i20 = field_name.lb(1); _i20 <= field_name.ub(1); ++_i20)
      field_name(_i20) = "";
    n = 1;
    hourly_prof_name(1) = emissions(1).hourly_fact;
    field_name(1) = emissions(1).var_name;
    if ((num_hourly_profs > 1)) {
      { const int _e21 = num_em_flds;
      for (l = 2; l <= _e21; ++l) {
        if ((![&]() { for (int _i22 = 1; _i22 <= (l - 1); ++_i22) if ((fstreq(std::string(emissions(_i22).hourly_fact), std::string(emissions(l).hourly_fact)))) return true; return false; }())) {
          n = (n + 1);
          hourly_prof_name(n) = emissions(l).hourly_fact;
          field_name(n) = emissions(l).var_name;
        }
      } }
    }
  }
  if ((firstcall || ukca_config.l_ukca_persist_off)) {
    { const int _e23 = num_em_flds;
    for (l = 1; l <= _e23; ++l) {
      if ((!(emissions(l).diags.p != nullptr))) {
        ilev = 1;
        if (emissions(l).three_dim) ilev = model_levels;
        emissions(l).diags = palloc(A3<double>(1, row_length, 1, rows, 1, ilev));
      }
    } }
  }
  hourly_scaling_all_2d = A3<double>(1, row_length, 1, rows, 1, num_hourly_profs);
  for (int _i25 = hourly_scaling_all.lb(2); _i25 <= hourly_scaling_all.ub(2); ++_i25)
    for (int _i24 = hourly_scaling_all.lb(1); _i24 <= hourly_scaling_all.ub(1); ++_i24)
      hourly_scaling_all(_i24, _i25) = 0.0;
  for (int _i28 = hourly_scaling_all_2d.lb(3); _i28 <= hourly_scaling_all_2d.ub(3); ++_i28)
    for (int _i27 = hourly_scaling_all_2d.lb(2); _i27 <= hourly_scaling_all_2d.ub(2); ++_i27)
      for (int _i26 = hourly_scaling_all_2d.lb(1); _i26 <= hourly_scaling_all_2d.ub(1); ++_i26)
        hourly_scaling_all_2d(_i26, _i27, _i28) = 0.0;
  { const int _e29 = num_hourly_profs;
  for (p = 1; p <= _e29; ++p) {
    hourly_emiss_factors(std::string(hourly_prof_name(p)), std::string(field_name(p)), &hourly_scaling(0));
    for (int _i30 = 0; _i30 <= 23; ++_i30)
      hourly_scaling_all(_i30, p) = hourly_scaling(_i30);
  } }
  { const int _e31 = rows;
  for (j = 1; j <= _e31; ++j) {
    { const int _e32 = row_length;
    for (i = 1; i <= _e32; ++i) {
      t_local = (fnint(((longitude(i, j) * 24.0) / 360.0)) + ihour);
      if ((t_local >= 24)) t_local = (t_local - 24);
      if ((t_local < 0)) t_local = (t_local + 24);
      { const int _e33 = num_hourly_profs;
      for (p = 1; p <= _e33; ++p) {
        hourly_scaling_all_2d(i, j, p) = hourly_scaling_all(t_local, p);
      } }
    } }
  } }
  { const int _e34 = num_em_flds;
  for (l = 1; l <= _e34; ++l) {
    k = (-1);
    mapped_tracer = " ";
    if (emissions(l).l_mode) {
      { const auto _c35 = emissions(l).moment;
      if (_c35 == moment_number) {
        k = nmr_index(emissions(l).mode);
      }
      else if (_c35 == moment_mass) {
        k = mmr_index(emissions(l).mode, emissions(l).component);
      }
      else {
        cmessage = "Moment must equal 0 or 3 (number or mass).";
        errcode = l;
        throw std::runtime_error("ukca_add_emiss: error exit (ereport)");
      }
      }
    } else {
      { const auto _c36 = ftrim(std::string(emissions(l).tracer_name));
      if (fstreq(std::string(_c36), std::string("NO_aircrft")) || fstreq(std::string(_c36), std::string("NO_lightng"))) {
        mapped_tracer = "NO        ";
      }
      else if (fstreq(std::string(_c36), std::string("SO2_low")) || fstreq(std::string(_c36), std::string("SO2_high")) || fstreq(std::string(_c36), std::string("SO2_nat"))) {
        mapped_tracer = "SO2       ";
      }
      else if (fstreq(std::string(_c36), std::string("CH4_wetlnd"))) {
        mapped_tracer = "CH4       ";
      }
      else {
        mapped_tracer = emissions(l).tracer_name;
      }
      }
      { const int _e37 = jpctr;
      for (m = 1; m <= _e37; ++m) {
        if ((fstreq(std::string(mapped_tracer), std::string(advt(m))))) {
          k = m;
          goto find_k_exit;
        }
      } }
      find_k_exit:;
    }
    for (int _i40 = emissions(l).diags.lb(3); _i40 <= emissions(l).diags.ub(3); ++_i40)
      for (int _i39 = emissions(l).diags.lb(2); _i39 <= emissions(l).diags.ub(2); ++_i39)
        for (int _i38 = emissions(l).diags.lb(1); _i38 <= emissions(l).diags.ub(1); ++_i38)
          emissions(l).diags(_i38, _i39, _i40) = 0.0;
    if ((k < 0)) {
      if ([&]() { for (int _i41 = 1; _i41 <= 11; ++_i41) if ((fstreq(std::string(aero_ems_species(_i41)), std::string(emissions(l).tracer_name)))) return true; return false; }()) {
        continue;
      } else {
        throw std::runtime_error("ukca_add_emiss: lines 632-642 not ported (not run in the BOMEX reference)");
      }
    }
    aero_scaling = 1.0;
    if (emissions(l).l_mode) {
      if (emissions(l).l_mode_so2) {
        aero_scaling = (((ukca_config.mode_parfrac / 100.0) * mm(cp_su)) / mm_gas(msotwo));
      } else if ((glomap_config.l_ukca_scale_biom_aer_ems && emissions(l).l_mode_biom)) {
        aero_scaling = glomap_config.biom_aer_ems_scaling;
      }
    } else if ((fstreq(std::string(ftrim(std::string(mapped_tracer))), std::string("SO2")))) {
      aero_scaling = ((1.0 - (ukca_config.mode_parfrac / 100.0)));
    }
    pp = (-1);
    { const int _e42 = num_hourly_profs;
    for (p = 1; p <= _e42; ++p) {
      if ((fstreq(std::string(emissions(l).hourly_fact), std::string(hourly_prof_name(p))))) {
        pp = p;
        goto get_scaling_factor_exit;
      }
    } }
    get_scaling_factor_exit:;
    if ((pp < 0)) {
      throw std::runtime_error("ukca_add_emiss: lines 682-685 not ported (not run in the BOMEX reference)");
    }
    for (int _i44 = 1; _i44 <= rows; ++_i44)
      for (int _i43 = 1; _i43 <= row_length; ++_i43)
        hourly_scaling_2d(_i43, _i44) = hourly_scaling_all_2d((_i43 - (1) + (hourly_scaling_all_2d.lb(1))), (_i44 - (1) + (hourly_scaling_all_2d.lb(2))), pp);
    if (ukca_config.l_cal360) {
      throw std::runtime_error("ukca_add_emiss: lines 696-706 not ported (not run in the BOMEX reference)");
    } else {
      daily_emiss_factors(std::string(emissions(l).daily_fact), std::string(emissions(l).var_name), &daily_scaling(1));
      fdaily_scaling = daily_scaling(iday_week);
    }
    if (((fstreq(std::string(mapped_tracer), std::string("CH4       "))) && ukca_config.l_ukca_prescribech4)) {
      for (int _i47 = 1; _i47 <= model_levels; ++_i47)
        for (int _i46 = 1; _i46 <= rows; ++_i46)
          for (int _i45 = 1; _i45 <= row_length; ++_i45)
            em_field(_i45, _i46, _i47, k) = 0.0;
      for (int _i49 = 1; _i49 <= rows; ++_i49)
        for (int _i48 = 1; _i48 <= row_length; ++_i48)
          tracers(_i48, _i49, surface_level, k) = atmospheric_ch4;
    } else {
      { const int _e50 = model_levels;
      for (ilev = 1; ilev <= _e50; ++ilev) {
        if (emissions(l).three_dim) {
          for (int _i52 = 1; _i52 <= rows; ++_i52)
            for (int _i51 = 1; _i51 <= row_length; ++_i51)
              em_field_2d(_i51, _i52) = ((((emissions(l).values((_i51 - (1) + (emissions(l).values.lb(1))), (_i52 - (1) + (emissions(l).values.lb(2))), ilev) * hourly_scaling_2d(_i51, _i52)) * fdaily_scaling) * aero_scaling) * emissions(l).vert_scaling_3d((_i51 - (1) + (emissions(l).vert_scaling_3d.lb(1))), (_i52 - (1) + (emissions(l).vert_scaling_3d.lb(2))), ilev));
          for (int _i54 = emissions(l).diags.lb(2); _i54 <= emissions(l).diags.ub(2); ++_i54)
            for (int _i53 = emissions(l).diags.lb(1); _i53 <= emissions(l).diags.ub(1); ++_i53)
              emissions(l).diags(_i53, _i54, ilev) = em_field_2d((_i53 - (emissions(l).diags.lb(1)) + (1)), (_i54 - (emissions(l).diags.lb(2)) + (1)));
        } else {
          for (int _i56 = 1; _i56 <= rows; ++_i56)
            for (int _i55 = 1; _i55 <= row_length; ++_i55)
              em_field_2d(_i55, _i56) = ((((emissions(l).values((_i55 - (1) + (emissions(l).values.lb(1))), (_i56 - (1) + (emissions(l).values.lb(2))), 1) * hourly_scaling_2d(_i55, _i56)) * fdaily_scaling) * aero_scaling) * emissions(l).vert_scaling_3d((_i55 - (1) + (emissions(l).vert_scaling_3d.lb(1))), (_i56 - (1) + (emissions(l).vert_scaling_3d.lb(2))), ilev));
          for (int _i58 = emissions(l).diags.lb(2); _i58 <= emissions(l).diags.ub(2); ++_i58)
            for (int _i57 = emissions(l).diags.lb(1); _i57 <= emissions(l).diags.ub(1); ++_i57)
              emissions(l).diags(_i57, _i58, 1) = (emissions(l).diags(_i57, _i58, 1) + em_field_2d((_i57 - (emissions(l).diags.lb(1)) + (1)), (_i58 - (emissions(l).diags.lb(2)) + (1))));
        }
        for (int _i60 = 1; _i60 <= rows; ++_i60)
          for (int _i59 = 1; _i59 <= row_length; ++_i59)
            em_field(_i59, _i60, ilev, k) = (em_field(_i59, _i60, ilev, k) + em_field_2d(_i59, _i60));
      } }
    }
  } }
  if (ukca_config.l_ukca_chem) {
    { const int _e61 = jpctr;
    for (k = 1; k <= _e61; ++k) {
      if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
        { const int _e65 = n_boundary_vals;
        for (l = 1; l <= _e65; ++l) {
          if (ukca_config.l_ukca_emsdrvn_ch4) {
            throw std::runtime_error("ukca_add_emiss: lines 781-907 not ported (not run in the BOMEX reference)");
          } else {
            if ((fstreq(std::string(advt(k)), std::string(lbc_spec(l))))) {
              for (int _i68 = 1; _i68 <= model_levels; ++_i68)
                for (int _i67 = 1; _i67 <= rows; ++_i67)
                  for (int _i66 = 1; _i66 <= row_length; ++_i66)
                    em_field(_i66, _i67, _i68, k) = 0;
              for (int _i70 = 1; _i70 <= rows; ++_i70)
                for (int _i69 = 1; _i69 <= row_length; ++_i69)
                  em_field(_i69, _i70, surface_level, k) = (((((lbc_mmr(l) - tracers(_i69, _i70, surface_level, k))) * mass(_i69, _i70, surface_level)) / surf_area(_i69, _i70)) / timestep);
            }
          }
        } }
      }
    } }
  }
  if ((!ukca_config.l_suppress_ems)) {
    { const int _e62 = n_tracers;
    for (k = 1; k <= _e62; ++k) {
      { const int _e63 = model_levels;
      for (ilev = 2; ilev <= _e63; ++ilev) {
        trsrce(rows, row_length, 0, 0, 0, 0, ptr(r_theta_levels), ptr(r_rho_levels), ptr(theta), ptr(q), ptr(qcl), ptr(qcf), ptr(exner_rho_levels), ptr(rho_r2), V2<double>{&tracers(1, 1, ilev, k), 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1}, V2<double>{&em_field(1, 1, ilev, k), 1, (row_length) - (1) + 1, 1, (rows) - (1) + 1}, ilev, timestep, 1, 1, 0.0);
      } }
      if ((!fstreq(std::string(nm_tracer(k)), std::string("H2O       ")))) {
        if (bl_tracer_mix == nullptr) throw std::runtime_error("ukca_add_emiss: procedure pointer bl_tracer_mix not associated");
        ::lfric::physics::uk::bl_tracer_mix(row_length, rows, bl_levels, ptr(r_theta_levels), ptr(r_rho_levels), ukca_config.nlev_ent_tr_mix, ptr(kent), ptr(kent_dsc), &em_field(1, 1, surface_level, k), ptr(ml_depth), ptr(zhsc), ptr(we_lim), ptr(t_frac), ptr(zrzi), ptr(we_lim_dsc), ptr(t_frac_dsc), ptr(zrzi_dsc), ptr(z_half), ptr(rhokh_rdz), ptr(dtrdz), &tracers(1, 1, 1, k));
      }
    } }
  }
  if (ukca_config.l_ukca_chem) {
    if (ukca_config.l_enable_diag_um) {
      throw std::runtime_error("ukca_add_emiss: lines 995-1054 not ported (not run in the BOMEX reference)");
    }
    if ((l_asad_use_chem_diags && l_asad_use_surf_ems)) {
      throw std::runtime_error("ukca_add_emiss: lines 1062-1075 not ported (not run in the BOMEX reference)");
    }
    if (((l_asad_use_chem_diags && l_asad_use_air_ems) && (!((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be))))) {
      throw std::runtime_error("ukca_add_emiss: lines 1083-1101 not ported (not run in the BOMEX reference)");
    }
    if (((((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) && (iso2 > 0)) && ukca_config.l_ukca_so2ems_expvolc)) {
      throw std::runtime_error("ukca_add_emiss: lines 1113-1154 not ported (not run in the BOMEX reference)");
    } else {
      for (int _i65 = 1; _i65 <= rows; ++_i65)
        for (int _i64 = 1; _i64 <= row_length; ++_i64)
          plumeria_height(_i64, _i65) = (-999.0);
    }
  }
  if (hourly_scaling_all_2d.allocated()) hourly_scaling_all_2d = decltype(hourly_scaling_all_2d)();
  if (tmp3dems.allocated()) tmp3dems = decltype(tmp3dems)();
  firstcall = false;
  return;
}

}  // namespace lfric::physics::uk
