// ukca_mode_tracer_maps_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_mode_tracer_maps_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_tracers_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/um_parcore.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_mode_tracer_maps_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// arrayloc (ukca_mode_tracer_maps_mod.f90 lines 204-241)
int arrayloc(V1<std::string> ch_arr_v, std::string ch_test) {
  V1<std::string> ch_arr = rebase(ch_arr_v, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ARRAYLOC";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int arrayloc = uninit_value<int>();
  arrayloc = (-99);
  { const int _e1 = ch_arr.size();
  for (i = 1; i <= _e1; ++i) {
    if ((fstreq(std::string(ftrim(std::string(fadjustl(std::string(ch_arr(i)))))), std::string(ftrim(std::string(fadjustl(std::string(ch_test)))))))) {
      arrayloc = i;
      goto find_arrayloc_exit;
    }
  } }
  find_arrayloc_exit:;
  return arrayloc;
}

// ukca_aero_tracer_init (ukca_mode_tracer_maps_mod.f90 lines 55-201)
void ukca_aero_tracer_init() {
  using ukca_tracers_mod::all_tracers_names;
  using ukca_tracers_mod::n_tracers;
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
  using um_parcore::mype;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  using ukca_mode_tracer_maps_mod::nmr_index;
  using ukca_mode_tracer_maps_mod::mmr_index;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_AERO_TRACER_INIT";
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!nmr_index.allocated())) {
    nmr_index = A1<int>(1, nmodes);
    for (int _i1 = nmr_index.lb(1); _i1 <= nmr_index.ub(1); ++_i1)
      nmr_index(_i1) = 0;
  }
  if ((!mmr_index.allocated())) {
    mmr_index = A2<int>(1, nmodes, 1, glomap_variables.ncp);
    for (int _i3 = mmr_index.lb(2); _i3 <= mmr_index.ub(2); ++_i3)
      for (int _i2 = mmr_index.lb(1); _i2 <= mmr_index.ub(1); ++_i2)
        mmr_index(_i2, _i3) = (-1);
  }
  { const int _e4 = n_tracers;
  for (i = 1; i <= _e4; ++i) {
    if ([&]() { for (int _i5 = 1; _i5 <= (8); ++_i5) if ((fstreq(std::string(mode_names(_i5)), std::string(fsubstr(all_tracers_names(i), 1, 7))))) return true; return false; }()) {
      imode = arrayloc(mode_names.view(), std::string(fsubstr(all_tracers_names(i), 1, 7)));
      { const auto _c6 = fsubstr(all_tracers_names(i), 9, 10);
      if (fstreq(std::string(_c6), std::string("N "))) {
        icp = 0;
      }
      else if (fstreq(std::string(_c6), std::string("SU"))) {
        icp = cp_su;
      }
      else if (fstreq(std::string(_c6), std::string("SS"))) {
        icp = cp_cl;
      }
      else if (fstreq(std::string(_c6), std::string("BC"))) {
        icp = cp_bc;
      }
      else if (fstreq(std::string(_c6), std::string("OM"))) {
        icp = cp_oc;
      }
      else if (fstreq(std::string(_c6), std::string("DU"))) {
        icp = cp_du;
      }
      else if (fstreq(std::string(_c6), std::string("SO"))) {
        icp = cp_so;
      }
      else if (fstreq(std::string(_c6), std::string("NH"))) {
        icp = cp_nh4;
      }
      else if (fstreq(std::string(_c6), std::string("NT"))) {
        icp = cp_no3;
      }
      else if (fstreq(std::string(_c6), std::string("NN"))) {
        icp = cp_nn;
      }
      else if (fstreq(std::string(_c6), std::string("MP"))) {
        icp = cp_mp;
      }
      else {
        icode = 1;
        cmessage = " Unknown component in CASE statement";
        umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_mode_setup")), nullptr, nullptr, nullptr, nullptr);
        throw std::runtime_error("ukca_aero_tracer_init: error exit (ereport)");
      }
      }
      if ((icp == 0)) {
        nmr_index(imode) = i;
      } else if ((icp > 0)) {
        mmr_index(imode, icp) = i;
      }
    }
  } }
  if (((printstatus >= prstatus_diag) && (mype == 0))) {
    throw std::runtime_error("ukca_aero_tracer_init: lines 179-184 not ported (not run in the BOMEX reference)");
  }
  if (((printstatus >= prstatus_diag) && (mype == 0))) {
    throw std::runtime_error("ukca_aero_tracer_init: lines 188-195 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
