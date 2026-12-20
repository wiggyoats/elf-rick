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
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_emiss_struct_mod.hpp"
#include "physics/ukca/gen/ukca_emiss_mode_mod.hpp"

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
  using ukca_emiss_mod::num_pmoc_modes;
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
  using ukca_emiss_mod::marine_oc_online;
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
    if ((!glomap_config.l_ukca_primss)) {
      throw std::runtime_error("ukca_onl_emiss_init: lines 510-513 not ported (not run in the BOMEX reference)");
    }
    num_pmoc_modes = [&]() { int _sum4 = 0; for (int _i3 = component.lb(1); _i3 <= component.ub(1); ++_i3)  if (component(_i3, this_cp_oc)) ++_sum4; return _sum4; }();
    ipmoc_first = ((num_cdf_em_flds + num_onln_em_flds) + 1);
    num_onln_em_flds = (num_onln_em_flds + (2 * num_pmoc_modes));
  } else {
    ipmoc_first = (-99);
  }
  if (glomap_config.l_ukca_primdu) {
    num_dust_modes = [&]() { int _sum6 = 0; for (int _i5 = component.lb(1); _i5 <= component.ub(1); ++_i5)  if (component(_i5, cp_du)) ++_sum6; return _sum6; }();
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
    num_dust_modes = [&]() { int _sum8 = 0; for (int _i7 = component.lb(1); _i7 <= component.ub(1); ++_i7)  if (component(_i7, cp_du)) ++_sum8; return _sum8; }();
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
    emissions(inox_light).var_name = "NOx_lightning_emissions";
    emissions(inox_light).tracer_name = "NO_lightng";
    emissions(inox_light).l_online = true;
    emissions(inox_light).units = "kg gridbox-1 s-1";
    emissions(inox_light).lng_name = (std::string("tendency of atmosphere mass content") + std::string(" of nitrogen monoxide expressed as nitrogen due to emission from lightning"));
    emissions(inox_light).hourly_fact = "none";
    emissions(inox_light).daily_fact = "none";
    emissions(inox_light).vert_fact = "all_levels";
    emissions(inox_light).three_dim = true;
    emissions(inox_light).lowest_lev = 1;
    emissions(inox_light).highest_lev = model_levels;
    emissions(inox_light).values = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
    emissions(inox_light).diags = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
    for (int _i11 = emissions(inox_light).values.lb(3); _i11 <= emissions(inox_light).values.ub(3); ++_i11)
      for (int _i10 = emissions(inox_light).values.lb(2); _i10 <= emissions(inox_light).values.ub(2); ++_i10)
        for (int _i9 = emissions(inox_light).values.lb(1); _i9 <= emissions(inox_light).values.ub(1); ++_i9)
          emissions(inox_light).values(_i9, _i10, _i11) = 0.0;
    for (int _i14 = emissions(inox_light).diags.lb(3); _i14 <= emissions(inox_light).diags.ub(3); ++_i14)
      for (int _i13 = emissions(inox_light).diags.lb(2); _i13 <= emissions(inox_light).diags.ub(2); ++_i13)
        for (int _i12 = emissions(inox_light).diags.lb(1); _i12 <= emissions(inox_light).diags.ub(1); ++_i12)
          emissions(inox_light).diags(_i12, _i13, _i14) = 0.0;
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
    emissions(idms_seaflux).var_name = "DMS_marine_emissions";
    emissions(idms_seaflux).tracer_name = "DMS       ";
    emissions(idms_seaflux).l_online = true;
    emissions(idms_seaflux).units = "kg m-2 s-1";
    emissions(idms_seaflux).lng_name = (std::string("tendency of atmosphere mass ") + std::string("content of dimethyl sulfide expressed as sulfur due to emission from sea"));
    emissions(idms_seaflux).hourly_fact = "none";
    emissions(idms_seaflux).daily_fact = "none";
    emissions(idms_seaflux).vert_fact = "surface";
    emissions(idms_seaflux).three_dim = false;
    emissions(idms_seaflux).lowest_lev = 1;
    emissions(idms_seaflux).highest_lev = 1;
    emissions(idms_seaflux).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
    emissions(idms_seaflux).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
    for (int _i17 = emissions(idms_seaflux).values.lb(3); _i17 <= emissions(idms_seaflux).values.ub(3); ++_i17)
      for (int _i16 = emissions(idms_seaflux).values.lb(2); _i16 <= emissions(idms_seaflux).values.ub(2); ++_i16)
        for (int _i15 = emissions(idms_seaflux).values.lb(1); _i15 <= emissions(idms_seaflux).values.ub(1); ++_i15)
          emissions(idms_seaflux).values(_i15, _i16, _i17) = 0.0;
    for (int _i20 = emissions(idms_seaflux).diags.lb(3); _i20 <= emissions(idms_seaflux).diags.ub(3); ++_i20)
      for (int _i19 = emissions(idms_seaflux).diags.lb(2); _i19 <= emissions(idms_seaflux).diags.ub(2); ++_i19)
        for (int _i18 = emissions(idms_seaflux).diags.lb(1); _i18 <= emissions(idms_seaflux).diags.ub(1); ++_i18)
          emissions(idms_seaflux).diags(_i18, _i19, _i20) = 0.0;
  }
  if (glomap_config.l_ukca_primss) {
    ecount = (iseasalt_first - 1);
    { const int _e21 = nmodes;
    for (imode = 1; imode <= _e21; ++imode) {
      { const int _e22 = moment_mass; const int _s23 = moment_step;
      for (imoment = moment_number; _s23 > 0 ? imoment <= _e22 : imoment >= _e22; imoment += _s23) {
        if ((mode(imode) && component(imode, this_cp_cl))) {
          ecount = (ecount + 1);
          emissions(ecount).var_name = "seasalt_online_emissions";
          emissions(ecount).tracer_name = "mode_emiss";
          emissions(ecount).from_emiss = iseasalt_first;
          emissions(ecount).l_mode = true;
          emissions(ecount).l_online = true;
          emissions(ecount).mode = imode;
          emissions(ecount).moment = imoment;
          emissions(ecount).component = this_cp_cl;
          if ((imoment == moment_number)) {
            emissions(ecount).units = "kg(air) m-2 s-1";
          } else {
            emissions(ecount).units = "kg m-2 s-1";
          }
          emissions(ecount).std_name = (std::string("tendency_of_atmosphere_mass_") + std::string("content_of_seasalt_dry_aerosol_due_to_emission"));
          emissions(ecount).hourly_fact = "none";
          emissions(ecount).daily_fact = "none";
          emissions(ecount).vert_fact = "surface";
          emissions(ecount).three_dim = false;
          emissions(ecount).lowest_lev = 1;
          emissions(ecount).highest_lev = 1;
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i26 = emissions(ecount).values.lb(3); _i26 <= emissions(ecount).values.ub(3); ++_i26)
            for (int _i25 = emissions(ecount).values.lb(2); _i25 <= emissions(ecount).values.ub(2); ++_i25)
              for (int _i24 = emissions(ecount).values.lb(1); _i24 <= emissions(ecount).values.ub(1); ++_i24)
                emissions(ecount).values(_i24, _i25, _i26) = 0.0;
          for (int _i29 = emissions(ecount).diags.lb(3); _i29 <= emissions(ecount).diags.ub(3); ++_i29)
            for (int _i28 = emissions(ecount).diags.lb(2); _i28 <= emissions(ecount).diags.ub(2); ++_i28)
              for (int _i27 = emissions(ecount).diags.lb(1); _i27 <= emissions(ecount).diags.ub(1); ++_i27)
                emissions(ecount).diags(_i27, _i28, _i29) = 0.0;
        }
      } }
    } }
  }
  if (glomap_config.l_ukca_prim_moc) {
    ecount = (ipmoc_first - 1);
    { const int _e30 = nmodes;
    for (imode = 1; imode <= _e30; ++imode) {
      { const int _e31 = moment_mass; const int _s32 = moment_step;
      for (imoment = moment_number; _s32 > 0 ? imoment <= _e31 : imoment >= _e31; imoment += _s32) {
        if ((mode(imode) && component(imode, this_cp_oc))) {
          ecount = (ecount + 1);
          emissions(ecount).var_name = marine_oc_online;
          emissions(ecount).tracer_name = "mode_emiss";
          emissions(ecount).from_emiss = ipmoc_first;
          emissions(ecount).l_mode = true;
          emissions(ecount).l_online = true;
          emissions(ecount).mode = imode;
          emissions(ecount).moment = imoment;
          emissions(ecount).component = this_cp_oc;
          if ((imoment == moment_number)) {
            emissions(ecount).units = "kg(air) m-2 s-1";
          } else {
            emissions(ecount).units = "kg m-2 s-1";
          }
          emissions(ecount).std_name = (std::string("tendency_of_atmosphere_mass_") + std::string("content_of_particulate_organic_matter_dry_aerosol_due_to_emission"));
          emissions(ecount).hourly_fact = "none";
          emissions(ecount).daily_fact = "none";
          emissions(ecount).vert_fact = "surface";
          emissions(ecount).three_dim = false;
          emissions(ecount).lowest_lev = 1;
          emissions(ecount).highest_lev = 1;
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i35 = emissions(ecount).values.lb(3); _i35 <= emissions(ecount).values.ub(3); ++_i35)
            for (int _i34 = emissions(ecount).values.lb(2); _i34 <= emissions(ecount).values.ub(2); ++_i34)
              for (int _i33 = emissions(ecount).values.lb(1); _i33 <= emissions(ecount).values.ub(1); ++_i33)
                emissions(ecount).values(_i33, _i34, _i35) = 0.0;
          for (int _i38 = emissions(ecount).diags.lb(3); _i38 <= emissions(ecount).diags.ub(3); ++_i38)
            for (int _i37 = emissions(ecount).diags.lb(2); _i37 <= emissions(ecount).diags.ub(2); ++_i37)
              for (int _i36 = emissions(ecount).diags.lb(1); _i36 <= emissions(ecount).diags.ub(1); ++_i36)
                emissions(ecount).diags(_i36, _i37, _i38) = 0.0;
        }
      } }
    } }
  }
  if (glomap_config.l_ukca_primdu) {
    ecount = (idust_first - 1);
    { const int _e39 = nmodes;
    for (imode = 1; imode <= _e39; ++imode) {
      { const int _e40 = moment_mass; const int _s41 = moment_step;
      for (imoment = moment_number; _s41 > 0 ? imoment <= _e40 : imoment >= _e40; imoment += _s41) {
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
          for (int _i44 = emissions(ecount).values.lb(3); _i44 <= emissions(ecount).values.ub(3); ++_i44)
            for (int _i43 = emissions(ecount).values.lb(2); _i43 <= emissions(ecount).values.ub(2); ++_i43)
              for (int _i42 = emissions(ecount).values.lb(1); _i42 <= emissions(ecount).values.ub(1); ++_i42)
                emissions(ecount).values(_i42, _i43, _i44) = 0.0;
          for (int _i47 = emissions(ecount).diags.lb(3); _i47 <= emissions(ecount).diags.ub(3); ++_i47)
            for (int _i46 = emissions(ecount).diags.lb(2); _i46 <= emissions(ecount).diags.ub(2); ++_i46)
              for (int _i45 = emissions(ecount).diags.lb(1); _i45 <= emissions(ecount).diags.ub(1); ++_i45)
                emissions(ecount).diags(_i45, _i46, _i47) = 0.0;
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
  for (int _i48 = (num_cdf_em_flds + 1); _i48 <= num_em_flds; ++_i48)
    emissions(_i48).l_update = false;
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
  using ukca_emiss_mod::inox_light;
  using ukca_emiss_mod::idms_seaflux;
  using ukca_emiss_mod::iseasalt_first;
  using ukca_emiss_mod::ipmoc_first;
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
    emissions(inox_light).values = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
    emissions(inox_light).diags = palloc(A3<double>(1, row_length, 1, rows, 1, model_levels));
    for (int _i3 = emissions(inox_light).values.lb(3); _i3 <= emissions(inox_light).values.ub(3); ++_i3)
      for (int _i2 = emissions(inox_light).values.lb(2); _i2 <= emissions(inox_light).values.ub(2); ++_i2)
        for (int _i1 = emissions(inox_light).values.lb(1); _i1 <= emissions(inox_light).values.ub(1); ++_i1)
          emissions(inox_light).values(_i1, _i2, _i3) = 0.0;
    for (int _i6 = emissions(inox_light).diags.lb(3); _i6 <= emissions(inox_light).diags.ub(3); ++_i6)
      for (int _i5 = emissions(inox_light).diags.lb(2); _i5 <= emissions(inox_light).diags.ub(2); ++_i5)
        for (int _i4 = emissions(inox_light).diags.lb(1); _i4 <= emissions(inox_light).diags.ub(1); ++_i4)
          emissions(inox_light).diags(_i4, _i5, _i6) = 0.0;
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
    emissions(idms_seaflux).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
    emissions(idms_seaflux).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
    for (int _i9 = emissions(idms_seaflux).values.lb(3); _i9 <= emissions(idms_seaflux).values.ub(3); ++_i9)
      for (int _i8 = emissions(idms_seaflux).values.lb(2); _i8 <= emissions(idms_seaflux).values.ub(2); ++_i8)
        for (int _i7 = emissions(idms_seaflux).values.lb(1); _i7 <= emissions(idms_seaflux).values.ub(1); ++_i7)
          emissions(idms_seaflux).values(_i7, _i8, _i9) = 0.0;
    for (int _i12 = emissions(idms_seaflux).diags.lb(3); _i12 <= emissions(idms_seaflux).diags.ub(3); ++_i12)
      for (int _i11 = emissions(idms_seaflux).diags.lb(2); _i11 <= emissions(idms_seaflux).diags.ub(2); ++_i11)
        for (int _i10 = emissions(idms_seaflux).diags.lb(1); _i10 <= emissions(idms_seaflux).diags.ub(1); ++_i10)
          emissions(idms_seaflux).diags(_i10, _i11, _i12) = 0.0;
  }
  if (glomap_config.l_ukca_primss) {
    ecount = (iseasalt_first - 1);
    { const int _e13 = nmodes;
    for (imode = 1; imode <= _e13; ++imode) {
      { const int _e14 = moment_mass; const int _s15 = moment_step;
      for (imoment = moment_number; _s15 > 0 ? imoment <= _e14 : imoment >= _e14; imoment += _s15) {
        if ((mode(imode) && component(imode, this_cp_cl))) {
          ecount = (ecount + 1);
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i18 = emissions(ecount).values.lb(3); _i18 <= emissions(ecount).values.ub(3); ++_i18)
            for (int _i17 = emissions(ecount).values.lb(2); _i17 <= emissions(ecount).values.ub(2); ++_i17)
              for (int _i16 = emissions(ecount).values.lb(1); _i16 <= emissions(ecount).values.ub(1); ++_i16)
                emissions(ecount).values(_i16, _i17, _i18) = 0.0;
          for (int _i21 = emissions(ecount).diags.lb(3); _i21 <= emissions(ecount).diags.ub(3); ++_i21)
            for (int _i20 = emissions(ecount).diags.lb(2); _i20 <= emissions(ecount).diags.ub(2); ++_i20)
              for (int _i19 = emissions(ecount).diags.lb(1); _i19 <= emissions(ecount).diags.ub(1); ++_i19)
                emissions(ecount).diags(_i19, _i20, _i21) = 0.0;
        }
      } }
    } }
  }
  if (glomap_config.l_ukca_prim_moc) {
    ecount = (ipmoc_first - 1);
    { const int _e22 = nmodes;
    for (imode = 1; imode <= _e22; ++imode) {
      { const int _e23 = moment_mass; const int _s24 = moment_step;
      for (imoment = moment_number; _s24 > 0 ? imoment <= _e23 : imoment >= _e23; imoment += _s24) {
        if ((mode(imode) && component(imode, this_cp_oc))) {
          ecount = (ecount + 1);
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i27 = emissions(ecount).values.lb(3); _i27 <= emissions(ecount).values.ub(3); ++_i27)
            for (int _i26 = emissions(ecount).values.lb(2); _i26 <= emissions(ecount).values.ub(2); ++_i26)
              for (int _i25 = emissions(ecount).values.lb(1); _i25 <= emissions(ecount).values.ub(1); ++_i25)
                emissions(ecount).values(_i25, _i26, _i27) = 0.0;
          for (int _i30 = emissions(ecount).diags.lb(3); _i30 <= emissions(ecount).diags.ub(3); ++_i30)
            for (int _i29 = emissions(ecount).diags.lb(2); _i29 <= emissions(ecount).diags.ub(2); ++_i29)
              for (int _i28 = emissions(ecount).diags.lb(1); _i28 <= emissions(ecount).diags.ub(1); ++_i28)
                emissions(ecount).diags(_i28, _i29, _i30) = 0.0;
        }
      } }
    } }
  }
  if (glomap_config.l_ukca_primdu) {
    ecount = (idust_first - 1);
    { const int _e31 = nmodes;
    for (imode = 1; imode <= _e31; ++imode) {
      { const int _e32 = moment_mass; const int _s33 = moment_step;
      for (imoment = moment_number; _s33 > 0 ? imoment <= _e32 : imoment >= _e32; imoment += _s33) {
        if ((mode(imode) && component(imode, cp_du))) {
          ecount = (ecount + 1);
          emissions(ecount).values = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          emissions(ecount).diags = palloc(A3<double>(1, row_length, 1, rows, 1, 1));
          for (int _i36 = emissions(ecount).values.lb(3); _i36 <= emissions(ecount).values.ub(3); ++_i36)
            for (int _i35 = emissions(ecount).values.lb(2); _i35 <= emissions(ecount).values.ub(2); ++_i35)
              for (int _i34 = emissions(ecount).values.lb(1); _i34 <= emissions(ecount).values.ub(1); ++_i34)
                emissions(ecount).values(_i34, _i35, _i36) = 0.0;
          for (int _i39 = emissions(ecount).diags.lb(3); _i39 <= emissions(ecount).diags.ub(3); ++_i39)
            for (int _i38 = emissions(ecount).diags.lb(2); _i38 <= emissions(ecount).diags.ub(2); ++_i38)
              for (int _i37 = emissions(ecount).diags.lb(1); _i37 <= emissions(ecount).diags.ub(1); ++_i37)
                emissions(ecount).diags(_i37, _i38, _i39) = 0.0;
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
  for (int _i40 = (num_cdf_em_flds + 1); _i40 <= num_em_flds; ++_i40)
    emissions(_i40).l_update = false;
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

// ukca_emiss_update_mode (ukca_emiss_mod.f90 lines 1925-2029)
void ukca_emiss_update_mode(int row_length, int rows, int model_levels, std::string tracer_name, lg three_dim, V3<double> emiss_values_v, double* emmas_p, double* emnum_p, lg* lmode_emiss_p, int& nlev, int& icp) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::boltzmann;
  using ukca_constants::pi;
  using ukca_mode_setup::nmodes;
  const auto& rgas = planet_constants_mod::r;
  V3<double> emiss_values = rebase(emiss_values_v, 1, 1, 1);
  V4<double> emmas{emmas_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V4<double> emnum{emnum_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (nmodes)};
  V1<lg> lmode_emiss{lmode_emiss_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_EMISS_UPDATE_MODE";
  [[maybe_unused]] A3<double> modemass(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] A3<double> modevol(1, row_length, 1, rows, 1, model_levels);
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] A1<double> mode_frac(1, nmodes);
  [[maybe_unused]] A1<double> mode_diam(1, nmodes);
  [[maybe_unused]] A1<double> mode_stdev(1, nmodes);
  [[maybe_unused]] double mm_da = uninit_value<double>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double lstdev = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ukca_def_mode_emiss(std::string(tracer_name), ptr(lmode_emiss), icp, ptr(mode_frac), ptr(mode_diam), ptr(mode_stdev), nullptr);
  if (three_dim) {
    nlev = model_levels;
  } else {
    nlev = 1;
  }
  mm_da = ((avogadro * boltzmann) / rgas);
  factor = (mm_da / avogadro);
  for (int _i3 = 1; _i3 <= model_levels; ++_i3)
    for (int _i2 = 1; _i2 <= rows; ++_i2)
      for (int _i1 = 1; _i1 <= row_length; ++_i1)
        modemass(_i1, _i2, _i3) = 0.0;
  for (int _i6 = 1; _i6 <= model_levels; ++_i6)
    for (int _i5 = 1; _i5 <= rows; ++_i5)
      for (int _i4 = 1; _i4 <= row_length; ++_i4)
        modevol(_i4, _i5, _i6) = 0.0;
  for (int _i10 = 1; _i10 <= nmodes; ++_i10)
    for (int _i9 = 1; _i9 <= model_levels; ++_i9)
      for (int _i8 = 1; _i8 <= rows; ++_i8)
        for (int _i7 = 1; _i7 <= row_length; ++_i7)
          emnum(_i7, _i8, _i9, _i10) = 0.0;
  for (int _i14 = 1; _i14 <= nmodes; ++_i14)
    for (int _i13 = 1; _i13 <= model_levels; ++_i13)
      for (int _i12 = 1; _i12 <= rows; ++_i12)
        for (int _i11 = 1; _i11 <= row_length; ++_i11)
          emmas(_i11, _i12, _i13, _i14) = 0.0;
  { const int _e15 = nmodes;
  for (imode = 1; imode <= _e15; ++imode) {
    if (lmode_emiss(imode)) {
      lstdev = std::log(mode_stdev(imode));
      for (int _i18 = 1; _i18 <= nlev; ++_i18)
        for (int _i17 = 1; _i17 <= rows; ++_i17)
          for (int _i16 = 1; _i16 <= row_length; ++_i16)
            modemass(_i16, _i17, _i18) = (emiss_values((_i16 - (1) + (emiss_values.lb(1))), (_i17 - (1) + (emiss_values.lb(2))), _i18) * mode_frac(imode));
      for (int _i21 = 1; _i21 <= model_levels; ++_i21)
        for (int _i20 = 1; _i20 <= rows; ++_i20)
          for (int _i19 = 1; _i19 <= row_length; ++_i19)
            emmas(_i19, _i20, _i21, imode) = modemass(_i19, _i20, _i21);
      for (int _i24 = 1; _i24 <= model_levels; ++_i24)
        for (int _i23 = 1; _i23 <= rows; ++_i23)
          for (int _i22 = 1; _i22 <= row_length; ++_i22)
            modevol(_i22, _i23, _i24) = ((1e27 * modemass(_i22, _i23, _i24)) / glomap_variables.rhocomp(icp));
      for (int _i27 = 1; _i27 <= model_levels; ++_i27)
        for (int _i26 = 1; _i26 <= rows; ++_i26)
          for (int _i25 = 1; _i25 <= row_length; ++_i25)
            emnum(_i25, _i26, _i27, imode) = ((modevol(_i25, _i26, _i27) * factor) / (((((pi / 6.0)) * (fipow(mode_diam(imode), 3))) * std::exp(((4.5 * lstdev) * lstdev)))));
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
