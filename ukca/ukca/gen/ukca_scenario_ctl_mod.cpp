// ukca_scenario_ctl_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_scenario_ctl_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/ukca_scenario_prescribed.hpp"

namespace lfric::physics::uk {

// ukca_scenario_ctl (ukca_scenario_ctl_mod.f90 lines 61-149)
void ukca_scenario_ctl(int n_boundary_vals, std::string* lbc_spec_p, int i_year, int i_day_number, double* lbc_mmr_p, lg perform_lumping) {
  using umprintmgr::prstatus_oper;
  using umprintmgr::printstatus;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::i_strat_lbc_wmoa1;
  using ukca_config_specification_mod::i_strat_lbc_env;
  V1<std::string> lbc_spec{lbc_spec_p, 1};
  V1<double> lbc_mmr{lbc_mmr_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SCENARIO_CTL";
  static lg l_first = true;
  [[maybe_unused]] int ierr = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const auto _c1 = ukca_config.i_strat_lbc_source;
  if (_c1 == i_strat_lbc_env) {
    if ((l_first && (printstatus >= prstatus_oper))) {
      throw std::runtime_error("ukca_scenario_ctl: lines 108-110 not ported (not run in the BOMEX reference)");
    }
    ukca_scenario_prescribed(n_boundary_vals, ptr(lbc_spec), ptr(lbc_mmr), perform_lumping);
  }
  else if (_c1 == i_strat_lbc_wmoa1) {
    throw std::runtime_error("ukca_scenario_ctl: lines 118-125 not ported (not run in the BOMEX reference)");
  }
  else {
    ierr = 1;
    throw std::runtime_error("ukca_scenario_ctl: error exit (ereport)");
  }
  }
  if ((printstatus >= prstatus_oper)) {
    throw std::runtime_error("ukca_scenario_ctl: lines 137-141 not ported (not run in the BOMEX reference)");
  }
  l_first = false;
  return;
}

}  // namespace lfric::physics::uk
