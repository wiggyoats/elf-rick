// ukca_diagnostics_set_ptrs_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_diagnostics_set_ptrs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_requests_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"

namespace lfric::physics::uk {

// set_diag_ptrs_3d_domain (ukca_diagnostics_set_ptrs_mod.f90 lines 285-499)
void set_diag_ptrs_3d_domain(int* error_code_ptr, ukca_config_spec_type& ukca_config, diagnostics_type& diagnostics, V3<double>* data_flat_real_p, V4<double>* data_fullht_real_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_diagnostics_type_mod::dgroup_flat_real;
  using ukca_diagnostics_type_mod::dgroup_fullht_real;
  using ukca_diagnostics_requests_mod::diag_requests;
  using ukca_config_specification_mod::diag2d_copy_out;
  using ukca_config_specification_mod::diag3d_copy_out;
  using ukca_missing_data_mod::imdi;
  V3<double> data_flat_real = data_flat_real_p ? rebase(*data_flat_real_p, 1, 1, 1) : V3<double>{};
  V4<double> data_fullht_real = data_fullht_real_p ? rebase(*data_fullht_real_p, 1, 1, 1, 1) : V4<double>{};
  const std::string routinename = "SET_DIAG_PTRS_3D_DOMAIN";
  [[maybe_unused]] int group = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string message_txt;
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  diagnostics.requests_ptr = diag_requests.view();
  if (diagnostics.requests_ptr(dgroup_flat_real).varnames.allocated()) {
    throw std::runtime_error("set_diag_ptrs_3d_domain: lines 362-393 not ported (not run in the BOMEX reference)");
  } else {
    diagnostics.n_request(dgroup_flat_real) = 0;
  }
  if (((*error_code_ptr) > 0)) {
    throw std::runtime_error("set_diag_ptrs_3d_domain: lines 403-406 not ported (not run in the BOMEX reference)");
  }
  if (diagnostics.requests_ptr(dgroup_fullht_real).varnames.allocated()) {
    throw std::runtime_error("set_diag_ptrs_3d_domain: lines 415-449 not ported (not run in the BOMEX reference)");
  } else {
    diagnostics.n_request(dgroup_fullht_real) = 0;
  }
  if (((*error_code_ptr) > 0)) {
    throw std::runtime_error("set_diag_ptrs_3d_domain: lines 459-462 not ported (not run in the BOMEX reference)");
  }
  if ((diag2d_copy_out != nullptr)) {
    diagnostics.dimension_out(dgroup_flat_real) = imdi;
  } else {
    diagnostics.dimension_out(dgroup_flat_real) = 2;
  }
  if ((diag3d_copy_out != nullptr)) {
    diagnostics.dimension_out(dgroup_fullht_real) = imdi;
  } else {
    diagnostics.dimension_out(dgroup_fullht_real) = 3;
  }
  if (((data_flat_real_p != nullptr) && (diagnostics.n_request(dgroup_flat_real) > 0))) {
    diagnostics.value_2d_real_ptr = data_flat_real.view();
  } else {
  }
  if (((data_fullht_real_p != nullptr) && (diagnostics.n_request(dgroup_fullht_real) > 0))) {
    diagnostics.value_3d_real_ptr = data_fullht_real.view();
  } else {
  }
  return;
}

}  // namespace lfric::physics::uk
