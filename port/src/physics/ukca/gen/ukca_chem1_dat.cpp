// ukca_chem1_dat (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_chem1_dat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"

namespace lfric::physics::uk {

// ukca_chem1_init (ukca_chem1_dat.f90 lines 574-973)
void ukca_chem1_init() {
  using ukca_config_specification_mod::ukca_config;
  using asad_mod::jddept;
  using asad_mod::jddepc;
  using asad_mod::jpspec;
  using asad_mod::jpbk;
  using asad_mod::jphk;
  using asad_mod::jppj;
  using asad_mod::jptk;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using ukca_chem_defs_mod::chch_defs;
  using ukca_chem_defs_mod::ratb_defs;
  using ukca_chem_defs_mod::rath_defs;
  using ukca_chem_defs_mod::ratj_defs;
  using ukca_chem_defs_mod::ratt_defs;
  using ukca_chem_defs_mod::depvel_defs;
  using ukca_chem_defs_mod::henry_defs;
  const int ichem_ver132 = 132;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHEM1_INIT";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] A1<int> isizes(1, 7);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!(((((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_tropisop) || ukca_config.l_ukca_offline) || ukca_config.l_ukca_cristrat)))) {
    if ((!chch_defs.allocated())) chch_defs = A1<chch_t>(1, jpspec);
    if ((!ratb_defs.allocated())) ratb_defs = A1<ratb_t>(1, jpbk);
    if ((!rath_defs.allocated())) rath_defs = A1<rath_t>(1, jphk);
    if ((!ratj_defs.allocated())) ratj_defs = A1<ratj_t>(1, jppj);
    if ((!ratt_defs.allocated())) ratt_defs = A1<ratt_t>(1, jptk);
    if ((!depvel_defs.allocated())) depvel_defs = A3<double>(1, jddept, 1, jddepc, 1, jpdd);
    if ((!henry_defs.allocated())) henry_defs = A2<double>(1, 6, 1, jpdw);
  }
  if (ukca_config.l_ukca_trop) {
    throw std::runtime_error("ukca_chem1_init: lines 616-630 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_raq) {
    throw std::runtime_error("ukca_chem1_init: lines 632-647 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_raqaero) {
    throw std::runtime_error("ukca_chem1_init: lines 649-663 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_aerchem) {
    throw std::runtime_error("ukca_chem1_init: lines 665-679 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_stratcfc) {
    throw std::runtime_error("ukca_chem1_init: lines 681-683 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_offline_be) {
    throw std::runtime_error("ukca_chem1_init: lines 685-700 not ported (not run in the BOMEX reference)");
  } else if ((!ukca_config.l_ukca_chem)) {
  } else if (((((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_tropisop) || ukca_config.l_ukca_offline) || ukca_config.l_ukca_cristrat)) {
    throw std::runtime_error("ukca_chem1_init: lines 710-801 not ported (not run in the BOMEX reference)");
  } else {
    throw std::runtime_error("ukca_chem1_init: lines 804-806 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_chem_aero && ukca_config.l_ukca_scale_soa_yield_mt)) {
    throw std::runtime_error("ukca_chem1_init: lines 811-811 not ported (not run in the BOMEX reference)");
  }
  if (((ukca_config.l_ukca_chem_aero && ukca_config.l_ukca_scale_soa_yield_isop) && (ukca_config.i_ukca_chem_version >= ichem_ver132))) {
    throw std::runtime_error("ukca_chem1_init: lines 816-816 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
