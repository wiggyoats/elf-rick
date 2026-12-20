// common_mode_setup_interface_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/common_mode_setup_interface_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_mode_setup.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// common_mode_setup_interface (common_mode_setup_interface_mod.f90 lines 44-219)
void common_mode_setup_interface(glomap_variables_type& glomap_variables_local, int i_mode_setup_in, lg l_radaer_in, int i_tune_bc_in, lg l_fix_nacl_density_in, lg l_fix_ukca_hygroscopicities_in, lg l_dust_mp_ageing) {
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
  using umprintmgr::ummessage;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "COMMON_MODE_SETUP_INTERFACE";
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const auto _c1 = i_mode_setup_in;
  if (_c1 == i_suss_4mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 123-128 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcoc_5mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 131-136 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcoc_4mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 139-144 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocso_5mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 147-152 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocso_4mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 155-160 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_du_2mode) {
    ukca_mode_duonly_2mode(glomap_variables_local, l_radaer_in, i_tune_bc_in, l_fix_nacl_density_in, l_fix_ukca_hygroscopicities_in, l_dust_mp_ageing);
  }
  else if (_c1 == i_sussbcocdu_7mode) {
    ukca_mode_sussbcocdu_7mode(glomap_variables_local, l_radaer_in, i_tune_bc_in, l_fix_nacl_density_in, l_fix_ukca_hygroscopicities_in, l_dust_mp_ageing);
  }
  else if (_c1 == i_sussbcocntnh_5mode_7cpt) {
    throw std::runtime_error("common_mode_setup_interface: lines 179-184 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_solinsol_6mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 187-192 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocduntnh_8mode_8cpt) {
    throw std::runtime_error("common_mode_setup_interface: lines 195-200 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == i_sussbcocdump_8mode) {
    throw std::runtime_error("common_mode_setup_interface: lines 203-208 not ported (not run in the BOMEX reference)");
  }
  else {
    cmessage = "i_mode_setup_in has unrecognised value";
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    errcode = 1;
    throw std::runtime_error("common_mode_setup_interface: error exit (ereport)");
  }
  }
}

}  // namespace lfric::physics::uk
