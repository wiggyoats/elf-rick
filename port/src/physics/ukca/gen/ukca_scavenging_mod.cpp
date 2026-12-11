// ukca_scavenging_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_scavenging_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_nmspec_mod.hpp"
#include "physics/ukca/modules/um_parcore.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_scavenging_mod.hpp"
#include "physics/ukca/gen/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_set_conv_indices (ukca_scavenging_mod.f90 lines 92-233)
void ukca_set_conv_indices() {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_names;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_nmspec_mod::nm_spec_active;
  using um_parcore::mype;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  using ukca_scavenging_mod::nmr_index_um;
  using ukca_scavenging_mod::mmr_index_um;
  const std::string routinename = "UKCA_SET_CONV_INDICES";
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ncp = &glomap_variables.ncp;
  if ((!mmr_index_um.allocated())) {
    mmr_index_um = A2<int>(1, nmodes, 1, (*ncp));
    for (int _i2 = mmr_index_um.lb(2); _i2 <= mmr_index_um.ub(2); ++_i2)
      for (int _i1 = mmr_index_um.lb(1); _i1 <= mmr_index_um.ub(1); ++_i1)
        mmr_index_um(_i1, _i2) = (-1);
  }
  if ((!nmr_index_um.allocated())) {
    nmr_index_um = A1<int>(1, nmodes);
    for (int _i3 = nmr_index_um.lb(1); _i3 <= nmr_index_um.ub(1); ++_i3)
      nmr_index_um(_i3) = 0;
  }
  { const int _e4 = nm_spec_active.size();
  for (i = 1; i <= _e4; ++i) {
    if ([&]() { for (int _i5 = 1; _i5 <= (8); ++_i5) if ((fstreq(std::string(mode_names(_i5)), std::string(fsubstr(nm_spec_active(i), 1, 7))))) return true; return false; }()) {
      imode = arrayloc(mode_names.view(), std::string(fsubstr(nm_spec_active(i), 1, 7)));
      { const auto _c6 = fsubstr(nm_spec_active(i), 9, 10);
      if (_c6 == "N ") {
        icp = 0;
      }
      else if (_c6 == "SU") {
        icp = cp_su;
      }
      else if (_c6 == "SS") {
        icp = cp_cl;
      }
      else if (_c6 == "BC") {
        icp = cp_bc;
      }
      else if (_c6 == "OM") {
        icp = cp_oc;
      }
      else if (_c6 == "DU") {
        icp = cp_du;
      }
      else if (_c6 == "SO") {
        icp = cp_so;
      }
      else if (_c6 == "NH") {
        icp = cp_nh4;
      }
      else if (_c6 == "NT") {
        icp = cp_no3;
      }
      else if (_c6 == "NN") {
        icp = cp_nn;
      }
      else if (_c6 == "MP") {
        icp = cp_mp;
      }
      else {
        icode = 1;
        cmessage = " Unknown component in case statement";
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
        throw std::runtime_error("ukca_set_conv_indices: error exit (ereport)");
      }
      }
      if ((icp == 0)) {
        nmr_index_um(imode) = i;
      } else if ((icp > 0)) {
        mmr_index_um(imode, icp) = i;
      }
    }
  } }
  if (((printstatus >= prstatus_diag) && (mype == 0))) {
    throw std::runtime_error("ukca_set_conv_indices: lines 212-217 not ported (not run in the BOMEX reference)");
  }
  if (((printstatus >= prstatus_diag) && (mype == 0))) {
    throw std::runtime_error("ukca_set_conv_indices: lines 221-228 not ported (not run in the BOMEX reference)");
  }
}

}  // namespace lfric::physics::uk
