// ukca_radaer_lfric_init_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_radaer_lfric_init_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_radaer_lfric_saved_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_radaer_lfric_init_mod.hpp"
#include "physics/ukca/gen/ukca_mode_setup.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_radaer_lfric_settings_mod.hpp"
#include "physics/ukca/gen/ukca_radaer_lfric_list_mod.hpp"

namespace lfric::physics::uk {

// ukca_radaer_lfric_init (ukca_radaer_lfric_init_mod.f90 lines 46-247)
void ukca_radaer_lfric_init(int i_mode_setup_in, int i_tune_bc_in, lg l_dust_mp_ageing, lg l_ukca_radaer_sustrat) {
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
  using ukca_config_specification_mod::glomap_variables_radaer;
  using ukca_radaer_lfric_saved_mod::ukca_radaer_lfric;
  using umprintmgr::ummessage;
  using ukca_radaer_lfric_init_mod::n_ukca_mode;
  using ukca_radaer_lfric_init_mod::n_ukca_cpnt;
  const lg l_radaer_in = true;
  const lg l_fix_nacl_density_in = true;
  const lg l_fix_ukca_hygroscopicities_in = true;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RADAER_LFRIC_INIT";
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const auto _c1 = i_mode_setup_in;
  if (_c1 == i_suss_4mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 136-141 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcoc_5mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 144-149 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcoc_4mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 152-157 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocso_5mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 160-165 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocso_4mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 168-173 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_du_2mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 176-181 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocdu_7mode) {
    ukca_mode_sussbcocdu_7mode(glomap_variables_radaer, l_radaer_in, i_tune_bc_in, l_fix_nacl_density_in, l_fix_ukca_hygroscopicities_in, l_dust_mp_ageing);
  }
  else if (_c1 == i_sussbcocntnh_5mode_7cpt) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 192-197 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_solinsol_6mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 200-205 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocduntnh_8mode_8cpt) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 208-213 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocdump_8mode) {
    throw std::runtime_error("ukca_radaer_lfric_init: lines 216-221 not ported (not run in the BOMEX reference)");
  }
  else {
    cmessage = "i_mode_setup_in has unrecognised value";
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    errcode = 1;
    throw std::runtime_error("ukca_radaer_lfric_init: error exit (ereport)");
  }
  }
  n_ukca_mode = 0;
  n_ukca_cpnt = 0;
  ukca_radaer_lfric_settings(l_ukca_radaer_sustrat, glomap_variables_radaer, ukca_radaer_lfric, n_ukca_mode, n_ukca_cpnt);
  ukca_radaer_lfric_list(i_mode_setup_in);
}

}  // namespace lfric::physics::uk
