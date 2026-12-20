// ukca_setup_chem_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_setup_chem_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_setup_chem (ukca_setup_chem_mod.f90 lines 51-468)
void ukca_setup_chem() {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::int_method_be_explicit;
  using ukca_config_specification_mod::int_method_nr;
  using ukca_config_specification_mod::i_ukca_chem_off;
  using ukca_config_specification_mod::i_ukca_chem_trop;
  using ukca_config_specification_mod::i_ukca_chem_raq;
  using ukca_config_specification_mod::i_ukca_chem_tropisop;
  using ukca_config_specification_mod::i_ukca_chem_strattrop;
  using ukca_config_specification_mod::i_ukca_chem_strat;
  using ukca_config_specification_mod::i_ukca_chem_offline;
  using ukca_config_specification_mod::i_ukca_chem_offline_be;
  using ukca_config_specification_mod::i_ukca_chem_cristrat;
  using ukca_config_specification_mod::int_method_none;
  using ukca_config_specification_mod::i_du_2mode;
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using asad_mod::jpbk;
  using asad_mod::jptk;
  using asad_mod::jppj;
  using asad_mod::jphk;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using asad_mod::jpcspf;
  using asad_mod::jpnr;
  using ukca_missing_data_mod::imdi;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SETUP_CHEM";
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const auto _c1 = ukca_config.i_ukca_chem;
  if (_c1 == i_ukca_chem_off) {
    ukca_config.l_ukca_chem = false;
    ukca_config.ukca_int_method = int_method_none;
    jpctr = 0;
    jpspec = 0;
    jpbk = 0;
    jptk = 0;
    jppj = 0;
    jphk = 0;
    jpdd = 0;
    jpdw = 0;
    jpcspf = 0;
  }
  else if (_c1 == i_ukca_chem_trop) {
    throw std::runtime_error("ukca_setup_chem: lines 111-139 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_ukca_chem_raq) {
    throw std::runtime_error("ukca_setup_chem: lines 143-184 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_ukca_chem_offline_be) {
    throw std::runtime_error("ukca_setup_chem: lines 188-201 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_ukca_chem_tropisop) {
    throw std::runtime_error("ukca_setup_chem: lines 204-222 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_ukca_chem_strattrop) {
    ukca_config.l_ukca_chem = true;
    ukca_config.l_ukca_strattrop = true;
    ukca_config.l_ukca_advh2o = true;
    ukca_config.ukca_int_method = int_method_nr;
    if (ukca_config.l_ukca_chem_aero) {
      ukca_config.l_ukca_achem = true;
      ukca_config.l_ukca_nr_aqchem = true;
    } else {
      throw std::runtime_error("ukca_setup_chem: lines 237-243 not ported (not run in the BOMEX reference)");
    }
  }
  else if (_c1 == i_ukca_chem_strat) {
    throw std::runtime_error("ukca_setup_chem: lines 247-264 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_ukca_chem_offline) {
    ukca_config.l_ukca_chem = true;
    ukca_config.l_ukca_offline = true;
    ukca_config.l_ukca_nr_aqchem = true;
    ukca_config.l_ukca_advh2o = false;
    ukca_config.ukca_int_method = int_method_nr;
  }
  else if (_c1 == i_ukca_chem_cristrat) {
    throw std::runtime_error("ukca_setup_chem: lines 275-294 not ported (not run in the BOMEX reference)");
  }
  else {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_setup_chem_mod")), nullptr, nullptr, nullptr, nullptr);
    cmessage = "Unknown chemistry scheme";
    errcode = std::abs(ukca_config.i_ukca_chem);
    throw std::runtime_error("ukca_setup_chem: error exit (ereport)");
  }
  }
  jpnr = (((jpbk + jptk) + jppj) + jphk);
  if (((ukca_config.ukca_int_method == int_method_nr) || (ukca_config.i_ukca_chem == i_ukca_chem_offline_be))) {
    if ((ukca_config.chem_timestep == imdi)) {
      throw std::runtime_error("ukca_setup_chem: lines 318-320 not ported (not run in the BOMEX reference)");
    }
  }
  if ((((ukca_config.ukca_int_method == int_method_be_explicit) && (ukca_config.i_ukca_chem != i_ukca_chem_offline_be)) && (ukca_config.i_ukca_chem != i_ukca_chem_raq))) {
    throw std::runtime_error("ukca_setup_chem: lines 328-335 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_trophet && (!ukca_config.l_ukca_mode))) {
    throw std::runtime_error("ukca_setup_chem: lines 340-344 not ported (not run in the BOMEX reference)");
  }
  if (ukca_config.l_ukca_mode) {
    if ((ukca_config.ukca_int_method == int_method_nr)) {
      if ((!ukca_config.l_ukca_nr_aqchem)) {
        throw std::runtime_error("ukca_setup_chem: lines 354-358 not ported (not run in the BOMEX reference)");
      }
    } else if ((ukca_config.ukca_int_method == int_method_none)) {
      if ((!((glomap_config.i_mode_setup == i_du_2mode)))) {
        throw std::runtime_error("ukca_setup_chem: lines 363-367 not ported (not run in the BOMEX reference)");
      }
    } else {
      throw std::runtime_error("ukca_setup_chem: lines 373-381 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ukca_config.l_ukca_chem_aero && ukca_config.l_seawater_dms)) {
    throw std::runtime_error("ukca_setup_chem: lines 388-406 not ported (not run in the BOMEX reference)");
  }
  if ((printstatus >= prstatus_diag)) {
    throw std::runtime_error("ukca_setup_chem: lines 411-463 not ported (not run in the BOMEX reference)");
  }
}

}  // namespace lfric::physics::uk
