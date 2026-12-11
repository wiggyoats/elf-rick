// ukca_diagnostics_output_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diagnostics_output_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"

namespace lfric::physics::uk {

// init_diag_status (ukca_diagnostics_output_mod.f90 lines 647-674)
void init_diag_status(diagnostics_type& diagnostics) {
  using ukca_diagnostics_type_mod::n_diag_group;
  [[maybe_unused]] int group = uninit_value<int>();
  { const int _e1 = n_diag_group;
  for (group = 1; group <= _e1; ++group) {
    if ((diagnostics.n_request(group) > 0)) {
      throw std::runtime_error("init_diag_status: lines 666-669 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

// output_diag_status (ukca_diagnostics_output_mod.f90 lines 677-735)
void output_diag_status(int* error_code_ptr, int& group, diagnostics_type& diagnostics, V1<int> status_flags_v, std::string* error_message_p, std::string* error_routine_p) {
  V1<int> status_flags = rebase(status_flags_v, 1);
  const std::string routinename = "OUTPUT_DIAG_STATUS";
  [[maybe_unused]] int n_req = uninit_value<int>();
  std::string message_txt;
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if (diagnostics.requests_ptr(group).varnames.allocated()) {
    throw std::runtime_error("output_diag_status: lines 716-722 not ported (not run in the BOMEX reference)");
  } else {
    n_req = 0;
  }
  if (((*error_code_ptr) > 0)) {
    throw std::runtime_error("output_diag_status: lines 728-729 not ported (not run in the BOMEX reference)");
  } else if ((n_req > 0)) {
    for (int _i1 = status_flags.lb(1); _i1 <= status_flags.ub(1); ++_i1)
      status_flags(_i1) = diagnostics.outvalue_status(group).status_flags((_i1 - (status_flags.lb(1)) + (diagnostics.outvalue_status(group).status_flags.lb(1))));
  }
  return;
}

// diag_status_dealloc (ukca_diagnostics_output_mod.f90 lines 738-761)
void diag_status_dealloc(diagnostics_type& diagnostics) {
  using ukca_diagnostics_type_mod::n_diag_group;
  [[maybe_unused]] int group = uninit_value<int>();
  { const int _e1 = 1; const int _s2 = (-1);
  for (group = n_diag_group; _s2 > 0 ? group <= _e1 : group >= _e1; group += _s2) {
    if (diagnostics.outvalue_status(group).status_flags.allocated()) {
      diagnostics.outvalue_status(group).status_flags = decltype(diagnostics.outvalue_status(group).status_flags)();
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
