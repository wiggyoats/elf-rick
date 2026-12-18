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

// update_skipped_diag_flags (ukca_diagnostics_output_mod.f90 lines 90-137)
void update_skipped_diag_flags(diagnostics_type& diagnostics) {
  using ukca_diagnostics_type_mod::n_diag_group;
  using ukca_diagnostics_type_mod::diag_status_requested;
  const std::string routinename = "UPDATE_SKIPPED_DIAG_FLAGS";
  [[maybe_unused]] int group = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i_master = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_diag_group;
  for (group = 1; group <= _e1; ++group) {
    { const int _e2 = diagnostics.n_request(group);
    for (i = 1; i <= _e2; ++i) {
      if ((diagnostics.outvalue_status(group).status_flags(i) == diag_status_requested)) {
        throw std::runtime_error("update_skipped_diag_flags: lines 127-130 not ported (not run in the BOMEX reference)");
      }
    } }
  } }
  return;
}

// update_diagnostics_2d_real (ukca_diagnostics_output_mod.f90 lines 212-290)
void update_diagnostics_2d_real(int* error_code_ptr, std::string diag_name, V2<double> field_v, diagnostics_type& diagnostics, int* i_diag_req_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_diagnostics_type_mod::dgroup_flat_real;
  V2<double> field = rebase(field_v, 1, 1);
  V1<int> i_diag_req{i_diag_req_p, 1};
  const std::string routinename = "UPDATE_DIAGNOSTICS_2D_REAL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  if ((diagnostics.n_request(dgroup_flat_real) > 0)) {
    throw std::runtime_error("update_diagnostics_2d_real: lines 270-284 not ported (not run in the BOMEX reference)");
  }
  return;
}

// seek_active_requests (ukca_diagnostics_output_mod.f90 lines 140-209)
void seek_active_requests(std::string diag_name, diagnostics_type& diagnostics, lg* l_check_group_p, int* i_diag_req_p, lg& l_active_requests) {
  using ukca_diagnostics_type_mod::n_diag_group;
  V1<lg> l_check_group{l_check_group_p, 1};
  V1<int> i_diag_req{i_diag_req_p, 1};
  const std::string routinename = "SEEK_ACTIVE_REQUESTS";
  [[maybe_unused]] int group = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= n_diag_group; ++_i1)
    i_diag_req(_i1) = 0;
  l_active_requests = false;
  { const int _e2 = n_diag_group;
  for (group = 1; group <= _e2; ++group) {
    if ((l_check_group(group) && (diagnostics.n_request(group) > 0))) {
      throw std::runtime_error("seek_active_requests: lines 195-201 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
