// ukca_emiss_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_emiss_struct_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_emiss_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_emiss_struct_mod.hpp"

namespace lfric::physics::uk {

// ukca_onl_emiss_init (ukca_emiss_mod.f90 lines 141-1520)
void ukca_onl_emiss_init(int row_length, int rows, int model_levels) {
  using ukca_emiss_struct_mod::ncdf_emissions;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::i_solinsol_6mode;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::moment_number;
  using ukca_mode_setup::moment_mass;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_normal;
  using ukca_emiss_mod::num_onln_em_flds;
  using ukca_emiss_mod::num_em_flds;
  using ukca_emiss_mod::num_cdf_em_flds;
  using ukca_emiss_mod::num_seasalt_modes;
  using ukca_emiss_mod::num_dust_modes;
  using ukca_emiss_mod::inox_light;
  using ukca_emiss_mod::ich4_wetl;
  using ukca_emiss_mod::ic5h8_ibvoc;
  using ukca_emiss_mod::ic10h16_ibvoc;
  using ukca_emiss_mod::ich3oh_ibvoc;
  using ukca_emiss_mod::ich3coch3_ibvoc;
  using ukca_emiss_mod::idms_seaflux;
  using ukca_emiss_mod::iseasalt_first;
  using ukca_emiss_mod::ipmoc_first;
  using ukca_emiss_mod::idust_first;
  using ukca_emiss_mod::ino3_first;
  using ukca_emiss_mod::inh4_first;
  using ukca_emiss_mod::iseasalt_hno3;
  using ukca_emiss_mod::idust_hno3;
  using ukca_emiss_mod::inano3_cond;
  using ukca_emiss_mod::ico_inferno;
  using ukca_emiss_mod::ich4_inferno;
  using ukca_emiss_mod::inox_inferno;
  using ukca_emiss_mod::iso2_inferno;
  using ukca_emiss_mod::ioc_inferno;
  using ukca_emiss_mod::ibc_inferno;
  using ukca_emiss_mod::ic2h4_inferno;
  using ukca_emiss_mod::ic2h6_inferno;
  using ukca_emiss_mod::ic3h8_inferno;
  using ukca_emiss_mod::ihcho_inferno;
  using ukca_emiss_mod::imecho_inferno;
  using ukca_emiss_mod::inh3_inferno;
  using ukca_emiss_mod::idms_inferno;
  using ukca_emiss_mod::emissions;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_ONL_EMISS_INIT";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int ecount = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] int ierror = uninit_value<int>();
  static int moment_step = (moment_mass - moment_number);
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int imoment = uninit_value<int>();
  [[maybe_unused]] int this_cp_cl = uninit_value<int>();
  [[maybe_unused]] int this_cp_bc = uninit_value<int>();
  [[maybe_unused]] int this_cp_oc = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  ierror = 0;
  if (ncdf_emissions.allocated()) {
    num_cdf_em_flds = std::max<int>(0, ncdf_emissions.size());
  } else {
    num_cdf_em_flds = 0;
  }
  num_onln_em_flds = 0;
  ic5h8_ibvoc = (-99);
  ic10h16_ibvoc = (-99);
  ich3oh_ibvoc = (-99);
  ich3coch3_ibvoc = (-99);
  ico_inferno = (-99);
  ich4_inferno = (-99);
  inox_inferno = (-99);
  iso2_inferno = (-99);
  ioc_inferno = (-99);
  ibc_inferno = (-99);
  ic2h4_inferno = (-99);
  ic2h6_inferno = (-99);
  ic3h8_inferno = (-99);
  ihcho_inferno = (-99);
  imecho_inferno = (-99);
  inh3_inferno = (-99);
  idms_inferno = (-99);
  if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
    inox_light = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + 1);
  }
  if ((ukca_config.l_ukca_qch4inter && ((!ukca_config.l_ukca_prescribech4)))) {
    ich4_wetl = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + 1);
  } else {
    ich4_wetl = (-99);
  }
  if (ukca_config.l_ukca_ibvoc) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 249-301 not ported (not run in the BOMEX reference)");
  }
  if ((glomap_config.i_mode_setup == i_solinsol_6mode)) {
    this_cp_cl = cp_su;
    this_cp_bc = cp_su;
    this_cp_oc = cp_su;
  } else {
    this_cp_cl = cp_cl;
    this_cp_bc = cp_bc;
    this_cp_oc = cp_oc;
  }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 319-485 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_seawater_dms) {
    idms_seaflux = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + 1);
  } else {
    idms_seaflux = (-99);
  }
  if (glomap_config.l_ukca_primss) {
    num_seasalt_modes = [&]() { int _sum2 = 0; for (int _i1 = component.lb(1); _i1 <= component.ub(1); ++_i1)  if (component(_i1, this_cp_cl)) ++_sum2; return _sum2; }();
    iseasalt_first = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + (2 * num_seasalt_modes));
  } else {
    iseasalt_first = (-99);
  }
  if (glomap_config.l_ukca_prim_moc) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 509-517 not ported (not run in the BOMEX reference)");
  } else {
    ipmoc_first = (-99);
  }
  if (glomap_config.l_ukca_primdu) {
    num_dust_modes = [&]() { int _sum4 = 0; for (int _i3 = component.lb(1); _i3 <= component.ub(1); ++_i3)  if (component(_i3, cp_du)) ++_sum4; return _sum4; }();
    idust_first = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + (2 * num_dust_modes));
  } else {
    idust_first = (-99);
  }
  if ((glomap_config.l_ukca_fine_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 533-538 not ported (not run in the BOMEX reference)");
  } else {
    ino3_first = (-99);
    inh4_first = (-99);
  }
  if ((glomap_config.l_ukca_coarse_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 546-551 not ported (not run in the BOMEX reference)");
  } else {
    iseasalt_hno3 = (-99);
    inano3_cond = (-99);
  }
  if ((((glomap_config.l_ukca_coarse_no3_prod) && (glomap_config.l_ukca_primdu)) && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    num_dust_modes = [&]() { int _sum6 = 0; for (int _i5 = component.lb(1); _i5 <= component.ub(1); ++_i5)  if (component(_i5, cp_du)) ++_sum6; return _sum6; }();
    idust_hno3 = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + (2 * num_dust_modes));
  } else {
    idust_hno3 = (-99);
  }
  num_em_flds = (num_cdf_em_flds + num_onln_em_flds);
  if ((printstatus >= prstatus_normal)) {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
  }
  emissions = A1<ukca_em_struct>(1, num_em_flds);
  ukca_em_struct_init(emissions.view());
  if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 586-613 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_qch4inter && ((!ukca_config.l_ukca_prescribech4)))) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 621-644 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_ibvoc) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 649-764 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 770-1119 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_seawater_dms) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 1125-1148 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primss) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 1157-1194 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_prim_moc) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 1203-1240 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primdu) {
    ecount = (idust_first - 1);
    { const int _e7 = nmodes;
    for (imode = 1; imode <= _e7; ++imode) {
      { const int _e8 = moment_mass; const int _s9 = moment_step;
      for (imoment = moment_number; _s9 > 0 ? imoment <= _e8 : imoment >= _e8; imoment += _s9) {
        if ((mode(imode) && component(imode, cp_du))) {
          ecount = (ecount + 1);
          emissions(ecount).var_name = "dust_online_emissions";
          emissions(ecount).tracer_name = "mode_emiss";
          emissions(ecount).from_emiss = idust_first;
          emissions(ecount).l_mode = true;
          emissions(ecount).l_online = true;
          emissions(ecount).mode = imode;
          emissions(ecount).moment = imoment;
          emissions(ecount).component = cp_du;
          if ((imoment == moment_number)) {
            emissions(ecount).units = "kg(air) m-2 s-1";
          } else {
            emissions(ecount).units = "kg m-2 s-1";
          }
          emissions(ecount).std_name = (std::string("tendency_of_atmosphere_mass_") + std::string("content_of_dust_dry_aerosol_due_to_emission"));
          emissions(ecount).hourly_fact = "none";
          emissions(ecount).daily_fact = "none";
          emissions(ecount).vert_fact = "surface";
          emissions(ecount).three_dim = false;
          emissions(ecount).lowest_lev = 1;
          emissions(ecount).highest_lev = 1;
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i12 = emissions(ecount).values.lb(3); _i12 <= emissions(ecount).values.ub(3); ++_i12)
            for (int _i11 = emissions(ecount).values.lb(2); _i11 <= emissions(ecount).values.ub(2); ++_i11)
              for (int _i10 = emissions(ecount).values.lb(1); _i10 <= emissions(ecount).values.ub(1); ++_i10)
                emissions(ecount).values(_i10, _i11, _i12) = 0.0;
          for (int _i15 = emissions(ecount).diags.lb(3); _i15 <= emissions(ecount).diags.ub(3); ++_i15)
            for (int _i14 = emissions(ecount).diags.lb(2); _i14 <= emissions(ecount).diags.ub(2); ++_i14)
              for (int _i13 = emissions(ecount).diags.lb(1); _i13 <= emissions(ecount).diags.ub(1); ++_i13)
                emissions(ecount).diags(_i13, _i14, _i15) = 0.0;
        }
      } }
    } }
  }
  if ((glomap_config.l_ukca_fine_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 1298-1379 not ported (not run in the BOMEX reference)");
  }
  if ((glomap_config.l_ukca_coarse_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 1384-1465 not ported (not run in the BOMEX reference)");
  }
  if ((((glomap_config.l_ukca_coarse_no3_prod) && (glomap_config.l_ukca_primdu)) && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_onl_emiss_init: lines 1471-1511 not ported (not run in the BOMEX reference)");
  }
  for (int _i16 = (num_cdf_em_flds + 1); _i16 <= num_em_flds; ++_i16)
    emissions(_i16).l_update = false;
  return;
}

// ukca_emiss_spatial_vars_init (ukca_emiss_mod.f90 lines 1527-1910)
void ukca_emiss_spatial_vars_init(int row_length, int rows, int model_levels) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::i_solinsol_6mode;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::moment_number;
  using ukca_mode_setup::moment_mass;
  using ukca_emiss_mod::num_em_flds;
  using ukca_emiss_mod::num_cdf_em_flds;
  using ukca_emiss_mod::idust_first;
  using ukca_emiss_mod::emissions;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_EMISS_SPATIAL_VARS_INIT";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int ecount = uninit_value<int>();
  static int moment_step = (moment_mass - moment_number);
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int imoment = uninit_value<int>();
  [[maybe_unused]] int this_cp_cl = uninit_value<int>();
  [[maybe_unused]] int this_cp_bc = uninit_value<int>();
  [[maybe_unused]] int this_cp_oc = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  if ((glomap_config.i_mode_setup == i_solinsol_6mode)) {
    this_cp_cl = cp_su;
    this_cp_bc = cp_su;
    this_cp_oc = cp_su;
  } else {
    this_cp_cl = cp_cl;
    this_cp_bc = cp_bc;
    this_cp_oc = cp_oc;
  }
  if ((ukca_config.i_ukca_light_param != i_light_param_off)) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1585-1588 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_qch4inter && ((!ukca_config.l_ukca_prescribech4)))) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1596-1599 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_ibvoc) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1604-1630 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_inferno) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1636-1752 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_seawater_dms) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1758-1761 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primss) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1770-1781 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_prim_moc) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1790-1801 not ported (not run in the BOMEX reference)");
  }
  if (glomap_config.l_ukca_primdu) {
    ecount = (idust_first - 1);
    { const int _e1 = nmodes;
    for (imode = 1; imode <= _e1; ++imode) {
      { const int _e2 = moment_mass; const int _s3 = moment_step;
      for (imoment = moment_number; _s3 > 0 ? imoment <= _e2 : imoment >= _e2; imoment += _s3) {
        if ((mode(imode) && component(imode, cp_du))) {
          ecount = (ecount + 1);
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i6 = emissions(ecount).values.lb(3); _i6 <= emissions(ecount).values.ub(3); ++_i6)
            for (int _i5 = emissions(ecount).values.lb(2); _i5 <= emissions(ecount).values.ub(2); ++_i5)
              for (int _i4 = emissions(ecount).values.lb(1); _i4 <= emissions(ecount).values.ub(1); ++_i4)
                emissions(ecount).values(_i4, _i5, _i6) = 0.0;
          for (int _i9 = emissions(ecount).diags.lb(3); _i9 <= emissions(ecount).diags.ub(3); ++_i9)
            for (int _i8 = emissions(ecount).diags.lb(2); _i8 <= emissions(ecount).diags.ub(2); ++_i8)
              for (int _i7 = emissions(ecount).diags.lb(1); _i7 <= emissions(ecount).diags.ub(1); ++_i7)
                emissions(ecount).diags(_i7, _i8, _i9) = 0.0;
        }
      } }
    } }
  }
  if ((glomap_config.l_ukca_fine_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1833-1856 not ported (not run in the BOMEX reference)");
  }
  if ((glomap_config.l_ukca_coarse_no3_prod && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1861-1884 not ported (not run in the BOMEX reference)");
  }
  if ((((glomap_config.l_ukca_coarse_no3_prod) && (glomap_config.l_ukca_primdu)) && ((!glomap_config.l_no3_prod_in_aero_step)))) {
    throw std::runtime_error("ukca_emiss_spatial_vars_init: lines 1890-1901 not ported (not run in the BOMEX reference)");
  }
  for (int _i10 = (num_cdf_em_flds + 1); _i10 <= num_em_flds; ++_i10)
    emissions(_i10).l_update = false;
  return;
}

// ukca_emiss_mode_map (ukca_emiss_mod.f90 lines 2043-2130)
void ukca_emiss_mode_map(int row_length, int rows, int model_levels, double* emmas_p, double* emnum_p, int emiss_levs, int icp, lg* lmode_emiss_p, int from_emiss) {
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::moment_number;
  using ukca_mode_setup::moment_mass;
  using ukca_emiss_mod::num_em_flds;
  using ukca_emiss_mod::emissions;
  V4<double> emmas{emmas_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V4<double> emnum{emnum_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V1<lg> lmode_emiss{lmode_emiss_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_EMISS_MODE_MAP";
  [[maybe_unused]] int nlev = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int imoment = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] lg lfound = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static int moment_step = (moment_mass - moment_number);
  std::string cmessage;
  [[maybe_unused]] int ierror = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  nlev = emiss_levs;
  { const int _e1 = nmodes;
  for (imode = 1; imode <= _e1; ++imode) {
    if (lmode_emiss(imode)) {
      { const int _e2 = moment_mass; const int _s3 = moment_step;
      for (imoment = moment_number; _s3 > 0 ? imoment <= _e2 : imoment >= _e2; imoment += _s3) {
        lfound = false;
        { const int _e4 = num_em_flds;
        for (l = 1; l <= _e4; ++l) {
          if (((((emissions(l).l_mode && (emissions(l).mode == imode)) && (emissions(l).component == icp)) && (emissions(l).moment == imoment)) && (emissions(l).from_emiss == from_emiss))) {
            { const auto _c5 = imoment;
            if (_c5 == moment_number) {
              for (int _i8 = 1; _i8 <= nlev; ++_i8)
                for (int _i7 = emissions(l).values.lb(2); _i7 <= emissions(l).values.ub(2); ++_i7)
                  for (int _i6 = emissions(l).values.lb(1); _i6 <= emissions(l).values.ub(1); ++_i6)
                    emissions(l).values(_i6, _i7, _i8) = emnum((_i6 - (emissions(l).values.lb(1)) + (1)), (_i7 - (emissions(l).values.lb(2)) + (1)), _i8, imode);
            }
            else if (_c5 == moment_mass) {
              for (int _i11 = 1; _i11 <= nlev; ++_i11)
                for (int _i10 = emissions(l).values.lb(2); _i10 <= emissions(l).values.ub(2); ++_i10)
                  for (int _i9 = emissions(l).values.lb(1); _i9 <= emissions(l).values.ub(1); ++_i9)
                    emissions(l).values(_i9, _i10, _i11) = emmas((_i9 - (emissions(l).values.lb(1)) + (1)), (_i10 - (emissions(l).values.lb(2)) + (1)), _i11, imode);
            }
            }
            lfound = true;
            goto find_mode_emissions_exit;
          }
        } }
        find_mode_emissions_exit:;
      } }
      if ((!lfound)) {
        throw std::runtime_error("ukca_emiss_mode_map: lines 2119-2122 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
