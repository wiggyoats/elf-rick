// ukca_environment_check_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_environment_check_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/ukca_environment_req_mod.hpp"

namespace lfric::physics::uk {

// check_environment (ukca_environment_check_mod.f90 lines 47-118)
void check_environment(int& n_fld_present, int& n_fld_missing) {
  const std::string routinename = "CHECK_ENVIRONMENT";
  [[maybe_unused]] V1<lg> available;
  [[maybe_unused]] V1<std::string> fieldnames;
  [[maybe_unused]] int i = uninit_value<int>();
  std::string i_char;
  std::string status_label;
  [[maybe_unused]] int error_code = uninit_value<int>();
  check_environment_availability(n_fld_present, n_fld_missing, &available);
  if ((n_fld_missing > 0)) {
    throw std::runtime_error("check_environment: lines 87-113 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
