// ukca_init (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_init.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_config_defs_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_um_legacy_mod.hpp"
#include "physics/ukca/gen/ukca_setup_chem_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_setup_indices.hpp"
#include "physics/ukca/gen/ukca_mode_setup_interface_mod.hpp"

namespace lfric::physics::uk {

// ukca_init (ukca_init.f90 lines 45-346)
void ukca_init() {
  using ukca_constants::isec_per_day;
  using ukca_constants::isec_per_hour;
  using asad_mod::cdt;
  using asad_mod::cdt_diag;
  using asad_mod::interval;
  using asad_mod::ncsteps;
  using asad_mod::ncsteps_factor;
  using asad_mod::tslimit;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::i_ukca_chem_off;
  using ukca_config_specification_mod::int_method_nr;
  using ukca_config_specification_mod::int_method_be_explicit;
  using ukca_config_specification_mod::int_method_impact;
  using ukca_config_specification_mod::i_suss_4mode;
  using ukca_config_specification_mod::i_sussbcoc_5mode;
  using ukca_config_specification_mod::i_sussbcoc_4mode;
  using ukca_config_specification_mod::i_sussbcocso_5mode;
  using ukca_config_specification_mod::i_sussbcocso_4mode;
  using ukca_config_specification_mod::i_du_2mode;
  using ukca_config_specification_mod::i_sussbcocdu_7mode;
  using ukca_config_specification_mod::i_sussbcocntnh_5mode_7cpt;
  using ukca_config_specification_mod::i_solinsol_6mode;
  using ukca_config_specification_mod::i_sussbcocduntnh_8mode_8cpt;
  using ukca_config_specification_mod::i_sussbcocdump_8mode;
  using ukca_config_defs_mod::n_mode_tracers;
  using ukca_mode_setup::nmodes;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  const int ichem_ver132 = 132;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_INIT";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int n_reqd_tracers = uninit_value<int>();
  static int errcode = 0;
  [[maybe_unused]] int timestep = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  check_settings(ukca_config, glomap_config);
  ukca_setup_chem();
  timestep = static_cast<int>(ukca_config.timestep);
  if (((timestep <= 0) || ((isec_per_hour % timestep) != 0))) {
    throw std::runtime_error("ukca_init: lines 140-142 not ported (not run in the BOMEX reference)");
  }
  ukca_config.timesteps_per_day = (isec_per_day / timestep);
  ukca_config.timesteps_per_hour = (isec_per_hour / timestep);
  if ((ukca_config.i_ukca_chem == i_ukca_chem_off)) {
    if (ukca_config.l_ukca_mode) {
      interval = (ukca_config.chem_timestep / timestep);
      cdt = static_cast<double>(ukca_config.chem_timestep);
    } else {
      interval = 1;
      cdt = static_cast<double>(timestep);
    }
    cdt_diag = cdt;
    ncsteps = 1;
    ncsteps_factor = 1;
  } else if ((ukca_config.ukca_int_method == int_method_nr)) {
    interval = (ukca_config.chem_timestep / timestep);
    ncsteps_factor = int(fipow(double(2), ukca_config.i_chem_timestep_halvings));
    ncsteps = ncsteps_factor;
    cdt_diag = static_cast<double>(ukca_config.chem_timestep);
    cdt = (cdt_diag / static_cast<double>(ncsteps_factor));
  } else if ((ukca_config.ukca_int_method == int_method_impact)) {
    if ((timestep < tslimit)) {
      ncsteps_factor = 1;
    } else {
      ncsteps_factor = 2;
    }
    interval = 1;
    ncsteps = ncsteps_factor;
    cdt = (static_cast<double>(timestep) / static_cast<double>(ncsteps_factor));
    cdt_diag = cdt;
  } else if ((ukca_config.ukca_int_method == int_method_be_explicit)) {
    interval = (ukca_config.chem_timestep / timestep);
    cdt = static_cast<double>(ukca_config.chem_timestep);
    cdt_diag = cdt;
    ncsteps = 1;
    ncsteps_factor = 1;
  } else {
    errcode = 2;
    throw std::runtime_error("ukca_init: error exit (ereport)");
  }
  if ((printstatus >= prstatus_oper)) {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_init")), nullptr, nullptr, nullptr, nullptr);
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_init")), nullptr, nullptr, nullptr, nullptr);
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_init")), nullptr, nullptr, nullptr, nullptr);
  }
  if ((std::abs(((cdt * ncsteps) - static_cast<double>((timestep * interval)))) > 1e-4)) {
    cmessage = " chemical timestep does not fit dynamical timestep";
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_init")), nullptr, nullptr, nullptr, nullptr);
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_init")), nullptr, nullptr, nullptr, nullptr);
    errcode = ukca_config.chem_timestep;
    throw std::runtime_error("ukca_init: error exit (ereport)");
  }
  if (ukca_config.l_ukca_mode) {
    if ((ukca_config.i_ukca_chem_version >= ichem_ver132)) {
      throw std::runtime_error("ukca_init: lines 235-257 not ported (not run in the BOMEX reference)");
    } else {
      if ((glomap_config.i_mode_setup == i_suss_4mode)) {
        throw std::runtime_error("ukca_init: lines 260-261 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_sussbcoc_5mode)) {
        throw std::runtime_error("ukca_init: lines 263-264 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_sussbcoc_4mode)) {
        throw std::runtime_error("ukca_init: lines 266-267 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_sussbcocso_5mode)) {
        throw std::runtime_error("ukca_init: lines 269-270 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_sussbcocso_4mode)) {
        throw std::runtime_error("ukca_init: lines 272-273 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_du_2mode)) {
        ukca_indices_nochem();
        ukca_indices_duonly_2mode();
      } else if ((glomap_config.i_mode_setup == i_sussbcocdu_7mode)) {
        ukca_indices_orgv1_soto3();
        ukca_indices_sussbcocdu_7mode();
      } else if ((glomap_config.i_mode_setup == i_sussbcocntnh_5mode_7cpt)) {
        throw std::runtime_error("ukca_init: lines 287-292 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_solinsol_6mode)) {
        throw std::runtime_error("ukca_init: lines 294-295 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_sussbcocduntnh_8mode_8cpt)) {
        throw std::runtime_error("ukca_init: lines 297-302 not ported (not run in the BOMEX reference)");
      } else if ((glomap_config.i_mode_setup == i_sussbcocdump_8mode)) {
        throw std::runtime_error("ukca_init: lines 304-305 not ported (not run in the BOMEX reference)");
      } else {
        throw std::runtime_error("ukca_init: lines 307-311 not ported (not run in the BOMEX reference)");
      }
    }
    ukca_mode_setup_interface(glomap_config.i_mode_setup, glomap_config.l_ukca_radaer, glomap_config.i_ukca_tune_bc, glomap_config.l_fix_nacl_density, glomap_config.l_fix_ukca_hygroscopicities, glomap_config.l_dust_mp_ageing);
    n_reqd_tracers = 0;
    { const int _e1 = nmodes;
    for (imode = 1; imode <= _e1; ++imode) {
      if (glomap_variables.mode(imode)) {
        { const int _e2 = glomap_variables.ncp;
        for (icp = 1; icp <= _e2; ++icp) {
          if (glomap_variables.component(imode, icp)) {
            n_reqd_tracers = (n_reqd_tracers + 1);
          }
        } }
      }
    } }
    n_mode_tracers = (n_reqd_tracers + [&]() { int _sum4 = 0; for (int _i3 = glomap_variables.mode_choice.lb(1); _i3 <= glomap_variables.mode_choice.ub(1); ++_i3)  _sum4 += (glomap_variables.mode_choice(_i3)); return _sum4; }());
  } else {
    throw std::runtime_error("ukca_init: lines 338-340 not ported (not run in the BOMEX reference)");
  }
  return;
}

// check_settings (ukca_init.f90 lines 349-1012)
void check_settings(ukca_config_spec_type& ukca_config, glomap_config_spec_type& glomap_config) {
  using ukca_um_legacy_mod::l_um_infrastructure;
  using ukca_um_legacy_mod::l_um_emissions_updates;
  using ukca_config_specification_mod::i_ukca_chem_off;
  using ukca_config_specification_mod::i_ukca_chem_raq;
  using ukca_config_specification_mod::i_ukca_chem_tropisop;
  using ukca_config_specification_mod::i_ukca_chem_strattrop;
  using ukca_config_specification_mod::i_ukca_chem_strat;
  using ukca_config_specification_mod::i_ukca_chem_offline;
  using ukca_config_specification_mod::i_ukca_chem_cristrat;
  using ukca_config_specification_mod::i_light_param_off;
  using ukca_config_specification_mod::i_light_param_pr;
  using ukca_config_specification_mod::i_light_param_luhar;
  using ukca_config_specification_mod::i_ukca_activation_arg;
  using ukca_config_specification_mod::i_top_bc;
  using ukca_config_specification_mod::i_top_bc_h2o;
  using ukca_config_specification_mod::i_du_2mode;
  using ukca_config_specification_mod::bl_tracer_mix;
  using asad_mod::nrsteps_max;
  const std::string routinename = "CHECK_SETTINGS";
  const int zhook_in = 0;
  const int zhook_out = 1;
  using ukca_config_specification_mod::i_ukca_chem_offline_be;
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  errcode = 0;
  if (((((glomap_config.biom_aer_ems_scaling < 0.0) || (glomap_config.biom_aer_ems_scaling > 30.0))) && glomap_config.l_ukca_scale_biom_aer_ems)) {
    throw std::runtime_error("check_settings: lines 415-417 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.seadms_ems_scaling < 0.0) || (ukca_config.seadms_ems_scaling > 10.0))) && ukca_config.l_ukca_scale_seadms_ems)) {
    throw std::runtime_error("check_settings: lines 424-426 not ported (not run in the BOMEX reference)");
  }
  if (((((glomap_config.sea_salt_ems_scaling < 0.0) || (glomap_config.sea_salt_ems_scaling > 10.0))) && glomap_config.l_ukca_scale_sea_salt_ems)) {
    throw std::runtime_error("check_settings: lines 433-435 not ported (not run in the BOMEX reference)");
  }
  if (((((glomap_config.marine_pom_ems_scaling < 0.0) || (glomap_config.marine_pom_ems_scaling > 10.0))) && glomap_config.l_ukca_scale_marine_pom_ems)) {
    throw std::runtime_error("check_settings: lines 442-444 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.soa_yield_scaling_mt < 0.0) || (ukca_config.soa_yield_scaling_mt > 5.0))) && ukca_config.l_ukca_scale_soa_yield_mt)) {
    throw std::runtime_error("check_settings: lines 451-453 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.soa_yield_scaling_isop < 0.0) || (ukca_config.soa_yield_scaling_isop > 10.0))) && ukca_config.l_ukca_scale_soa_yield_isop)) {
    throw std::runtime_error("check_settings: lines 460-462 not ported (not run in the BOMEX reference)");
  }
  if ((((((glomap_config.mode_activation_dryr < 20.0) || (glomap_config.mode_activation_dryr > 100.0))) && ukca_config.l_ukca_mode) && ((glomap_config.i_mode_setup != i_du_2mode)))) {
    throw std::runtime_error("check_settings: lines 470-472 not ported (not run in the BOMEX reference)");
  }
  if ((((((glomap_config.mode_incld_so2_rfrac < 0.0) || (glomap_config.mode_incld_so2_rfrac > 1.0))) && ukca_config.l_ukca_mode) && ((glomap_config.i_mode_setup != i_du_2mode)))) {
    throw std::runtime_error("check_settings: lines 480-482 not ported (not run in the BOMEX reference)");
  }
  if ((((ukca_config.i_ukca_chem != i_ukca_chem_off) && ((!ukca_config.l_ukca_emissions_off))) && (ukca_config.i_ukca_light_param != i_light_param_off))) {
    if (((ukca_config.i_ukca_chem == i_ukca_chem_offline) || (ukca_config.i_ukca_chem == i_ukca_chem_offline_be))) {
      throw std::runtime_error("check_settings: lines 493-495 not ported (not run in the BOMEX reference)");
    }
    if (((ukca_config.lightnox_scale_fac < 0.0) || (ukca_config.lightnox_scale_fac > 10.0))) {
      throw std::runtime_error("check_settings: lines 500-502 not ported (not run in the BOMEX reference)");
    }
    if (((ukca_config.i_ukca_light_param < 1) || (ukca_config.i_ukca_light_param > 3))) {
      throw std::runtime_error("check_settings: lines 506-508 not ported (not run in the BOMEX reference)");
    }
  }
  if ((((!ukca_config.l_param_conv)) && ((ukca_config.i_ukca_chem != i_ukca_chem_off)))) {
    throw std::runtime_error("check_settings: lines 515-519 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_ageair) {
    throw std::runtime_error("check_settings: lines 524-543 not ported (not run in the BOMEX reference)");
  }
  if ((((((ukca_config.i_ukca_chem == i_ukca_chem_strat) || (ukca_config.i_ukca_chem == i_ukca_chem_strattrop)) || (ukca_config.i_ukca_chem == i_ukca_chem_tropisop)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline)) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat))) {
    if (((ukca_config.nrsteps < 0) || (ukca_config.nrsteps > nrsteps_max))) {
      throw std::runtime_error("check_settings: lines 555-558 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_quasinewton) {
      if ((ukca_config.i_ukca_quasinewton_end < ukca_config.i_ukca_quasinewton_start)) {
        throw std::runtime_error("check_settings: lines 564-569 not ported (not run in the BOMEX reference)");
      }
      if ((((ukca_config.i_ukca_quasinewton_start < 2)) || ((ukca_config.i_ukca_quasinewton_start > 50)))) {
        throw std::runtime_error("check_settings: lines 573-577 not ported (not run in the BOMEX reference)");
      }
      if ((((ukca_config.i_ukca_quasinewton_end < 2)) || ((ukca_config.i_ukca_quasinewton_end > 50)))) {
        throw std::runtime_error("check_settings: lines 581-585 not ported (not run in the BOMEX reference)");
      }
    }
    if ((ukca_config.i_chem_timestep_halvings < 0)) {
      throw std::runtime_error("check_settings: lines 591-593 not ported (not run in the BOMEX reference)");
    }
    if ((ukca_config.i_chem_timestep_halvings > 5)) {
      throw std::runtime_error("check_settings: lines 596-598 not ported (not run in the BOMEX reference)");
    }
  }
  if ((!((((((ukca_config.i_ukca_chem == i_ukca_chem_strat) || (ukca_config.i_ukca_chem == i_ukca_chem_strattrop)) || (ukca_config.i_ukca_chem == i_ukca_chem_tropisop)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline)) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat))))) {
    if (ukca_config.l_ukca_asad_columns) {
      errcode = 18;
    }
  }
  if ((!((((((ukca_config.i_ukca_chem == i_ukca_chem_strat) || (ukca_config.i_ukca_chem == i_ukca_chem_strattrop)) || (ukca_config.i_ukca_chem == i_ukca_chem_tropisop)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline)) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat))))) {
    if (ukca_config.l_ukca_debug_asad) {
      errcode = 19;
    }
  }
  if ((((((ukca_config.i_ukca_chem == i_ukca_chem_strattrop) || (ukca_config.i_ukca_chem == i_ukca_chem_strat)) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat))) && (((ukca_config.i_ukca_topboundary < 0) || (ukca_config.i_ukca_topboundary > 4))))) {
    throw std::runtime_error("check_settings: lines 635-640 not ported (not run in the BOMEX reference)");
  }
  if ((((!ukca_config.l_ukca_h2o_feedback)) && ((ukca_config.i_ukca_topboundary == i_top_bc_h2o)))) {
    throw std::runtime_error("check_settings: lines 646-648 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.i_ukca_topboundary == i_top_bc_h2o)) && ((ukca_config.i_ukca_chem != i_ukca_chem_strat))) && ((ukca_config.i_ukca_chem != i_ukca_chem_strattrop)))) {
    throw std::runtime_error("check_settings: lines 655-657 not ported (not run in the BOMEX reference)");
  }
  if ((((((ukca_config.i_ukca_topboundary >= i_top_bc)) && ((ukca_config.i_ukca_chem != i_ukca_chem_strattrop))) && ((ukca_config.i_ukca_chem != i_ukca_chem_strat))) && ((ukca_config.i_ukca_chem != i_ukca_chem_cristrat)))) {
    throw std::runtime_error("check_settings: lines 665-668 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_inferno_ch4 && ukca_config.l_ukca_prescribech4)) {
    throw std::runtime_error("check_settings: lines 672-676 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_ro2_ntp) {
    throw std::runtime_error("check_settings: lines 681-691 not ported (not run in the BOMEX reference)");
  } else {
    if ((ukca_config.i_ukca_chem == i_ukca_chem_cristrat)) {
      throw std::runtime_error("check_settings: lines 695-698 not ported (not run in the BOMEX reference)");
    }
  }
  if (ukca_config.l_ukca_ro2_perm) {
    throw std::runtime_error("check_settings: lines 704-714 not ported (not run in the BOMEX reference)");
  } else {
    if ((ukca_config.i_ukca_chem == i_ukca_chem_cristrat)) {
      throw std::runtime_error("check_settings: lines 718-721 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ukca_config.l_ukca_ddepo3_ocean && (!ukca_config.l_ukca_intdd))) {
    throw std::runtime_error("check_settings: lines 726-729 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_deposition_jules && (!ukca_config.l_ukca_intdd))) {
    throw std::runtime_error("check_settings: lines 734-737 not ported (not run in the BOMEX reference)");
  }
  if ((((glomap_config.i_ukca_activation_scheme == i_ukca_activation_arg)) && ((((glomap_config.i_ukca_nwbins < 1)) || ((glomap_config.i_ukca_nwbins > 20)))))) {
    throw std::runtime_error("check_settings: lines 743-745 not ported (not run in the BOMEX reference)");
  }
  if ((((((ukca_config.i_ukca_chem == i_ukca_chem_strat) || (ukca_config.i_ukca_chem == i_ukca_chem_strattrop)) || (ukca_config.i_ukca_chem == i_ukca_chem_tropisop)) || (ukca_config.i_ukca_chem == i_ukca_chem_offline)) || (ukca_config.i_ukca_chem == i_ukca_chem_cristrat))) {
    if ((ukca_config.i_ukca_chem_version < 107)) {
      throw std::runtime_error("check_settings: lines 756-758 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ukca_config.l_ukca_classic_hetchem && (ukca_config.i_ukca_chem != i_ukca_chem_raq))) {
    throw std::runtime_error("check_settings: lines 766-768 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_classic_hetchem && ukca_config.l_ukca_chem_aero)) {
    throw std::runtime_error("check_settings: lines 771-775 not ported (not run in the BOMEX reference)");
  }
  if ((((ukca_config.l_ukca_het_psc && (ukca_config.i_ukca_chem != i_ukca_chem_strattrop)) && (ukca_config.i_ukca_chem != i_ukca_chem_strat)) && (ukca_config.i_ukca_chem != i_ukca_chem_cristrat))) {
    throw std::runtime_error("check_settings: lines 783-786 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.l_ukca_trophet && (ukca_config.i_ukca_chem != i_ukca_chem_tropisop)) && (ukca_config.i_ukca_chem != i_ukca_chem_strattrop)) && (ukca_config.i_ukca_chem != i_ukca_chem_cristrat)) && (ukca_config.i_ukca_chem != i_ukca_chem_raq))) {
    throw std::runtime_error("check_settings: lines 795-798 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_use_classic_so4 && (!((ukca_config.l_ukca_het_psc || ukca_config.l_ukca_classic_hetchem))))) {
    throw std::runtime_error("check_settings: lines 806-809 not ported (not run in the BOMEX reference)");
  }
  if ((((((ukca_config.l_use_classic_soot || ukca_config.l_use_classic_ocff) || ukca_config.l_use_classic_biogenic) || ukca_config.l_use_classic_seasalt)) && (!ukca_config.l_ukca_classic_hetchem))) {
    throw std::runtime_error("check_settings: lines 815-818 not ported (not run in the BOMEX reference)");
  }
  if ((((!ukca_config.l_use_gridbox_mass)) && (((((ukca_config.i_ukca_chem != i_ukca_chem_off) && ukca_config.l_enable_diag_um)) || ((((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) && (!ukca_config.l_ukca_emissions_off))))))) {
    throw std::runtime_error("check_settings: lines 831-835 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_intph) {
    throw std::runtime_error("check_settings: lines 843-862 not ported (not run in the BOMEX reference)");
  }
  if ((!l_um_infrastructure)) {
    if (((ukca_config.i_ukca_light_param == i_light_param_pr) || (ukca_config.i_ukca_light_param == i_light_param_luhar))) {
      cmessage = "Lightning NOx parameterization is only supported for UM grids";
      errcode = 43;
      throw std::runtime_error("check_settings: error exit (ereport)");
    }
    if (ukca_config.l_enable_diag_um) {
      cmessage = "No support for UM diagnostics outside the UM";
      errcode = 44;
      throw std::runtime_error("check_settings: error exit (ereport)");
    }
    if (ukca_config.l_environ_z_top) {
      cmessage = "Override of top-of-model height is not allowed outside the UM";
      errcode = 45;
      throw std::runtime_error("check_settings: error exit (ereport)");
    }
  }
  if ((((!l_um_emissions_updates)) || ((!(bl_tracer_mix != nullptr))))) {
    throw std::runtime_error("check_settings: lines 888-894 not ported (not run in the BOMEX reference)");
  }
  if (((((glomap_config.i_ukca_tune_bc < 0) || (glomap_config.i_ukca_tune_bc > 2))) && glomap_config.l_ukca_radaer)) {
    throw std::runtime_error("check_settings: lines 900-902 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_fix_tropopause_level) {
    if (((ukca_config.fixed_tropopause_level < 1) || (ukca_config.fixed_tropopause_level > ukca_config.model_levels))) {
      throw std::runtime_error("check_settings: lines 909-911 not ported (not run in the BOMEX reference)");
    }
  }
  if (((((!ukca_config.l_use_gridbox_volume)) && (ukca_config.i_ukca_chem != i_ukca_chem_off)) && ukca_config.l_enable_diag_um)) {
    throw std::runtime_error("check_settings: lines 920-923 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_so2ems_plumeria && (!ukca_config.l_ukca_so2ems_expvolc))) {
    throw std::runtime_error("check_settings: lines 928-930 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.dry_depvel_so2_scaling < 0.0) || (ukca_config.dry_depvel_so2_scaling > 10.0))) && ukca_config.l_ukca_scale_ppe)) {
    throw std::runtime_error("check_settings: lines 937-939 not ported (not run in the BOMEX reference)");
  }
  if (((((ukca_config.anth_so2_ems_scaling < 0.0) || (ukca_config.anth_so2_ems_scaling > 10.0))) && ukca_config.l_ukca_scale_ppe)) {
    throw std::runtime_error("check_settings: lines 946-948 not ported (not run in the BOMEX reference)");
  }
  if (((((glomap_config.dry_depvel_acc_scaling < 0.0) || (glomap_config.dry_depvel_acc_scaling > 10.0))) && ukca_config.l_ukca_scale_ppe)) {
    throw std::runtime_error("check_settings: lines 955-957 not ported (not run in the BOMEX reference)");
  }
  if (((((glomap_config.acc_cor_scav_scaling < 0.0) || (glomap_config.acc_cor_scav_scaling > 10.0))) && ukca_config.l_ukca_scale_ppe)) {
    throw std::runtime_error("check_settings: lines 964-966 not ported (not run in the BOMEX reference)");
  }
  if (((((glomap_config.sigma_updraught_scaling < 0.0) || (glomap_config.sigma_updraught_scaling > 10.0))) && ukca_config.l_ukca_scale_ppe)) {
    throw std::runtime_error("check_settings: lines 973-975 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_mode && ((glomap_config.i_mode_setup == i_du_2mode)))) {
    if (ukca_config.l_ukca_chem) {
      throw std::runtime_error("check_settings: lines 982-984 not ported (not run in the BOMEX reference)");
    }
    if ((glomap_config.l_mode_bhn_on || glomap_config.l_mode_bln_on)) {
      throw std::runtime_error("check_settings: lines 987-989 not ported (not run in the BOMEX reference)");
    }
    if (glomap_config.l_dust_mp_ageing) {
      throw std::runtime_error("check_settings: lines 992-994 not ported (not run in the BOMEX reference)");
    }
  }
  if (((ukca_config.i_ukca_chem != i_ukca_chem_off) && ((((ukca_config.bl_levels < 1) || (ukca_config.bl_levels > ukca_config.model_levels)) || (((ukca_config.bl_levels == ukca_config.model_levels) && (ukca_config.model_levels > 1))))))) {
    throw std::runtime_error("check_settings: lines 1005-1007 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
