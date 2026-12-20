// ukca_error_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_error_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// error_report (ukca_error_mod.f90 lines 74-180)
void error_report(int i_error_method, int* error_code_ptr, std::string msg_in, std::string locn_in, std::string* msg_out_p, std::string* locn_out_p) {
  const std::string term_suffix = " - UKCA TERMINATING";
  const std::string routinename = "ERROR_REPORT";
  [[maybe_unused]] int ereport_code = uninit_value<int>();
  std::string ereport_msg;
  throw std::runtime_error("error_report: lines 125-179 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
