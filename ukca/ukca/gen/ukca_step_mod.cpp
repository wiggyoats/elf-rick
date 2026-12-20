// ukca_step_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_step_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_diagnostics_type_mod.hpp"
#include "physics/ukca/modules/ukca_tracers_mod.hpp"
#include "physics/ukca/modules/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/ukca_diagnostics_set_ptrs_mod.hpp"
#include "physics/ukca/gen/ukca_diagnostics_output_mod.hpp"
#include "physics/ukca/gen/ukca_tracers_mod.hpp"
#include "physics/ukca/gen/ukca_ntp_mod.hpp"
#include "physics/ukca/gen/ukca_main1-ukca_main1.hpp"

namespace lfric::physics::uk {

// ukca_step_3d_domain (ukca_step_mod.f90 lines 266-436)
void ukca_step_3d_domain(int timestep_number, int* current_time_p, A4<double>& tracer_data_parent, A4<double>& ntp_data_parent, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, int& error_code, int* previous_time_p, A1<double>* eta_theta_levels_p, V1<int>* diag_status_flat_real_p, V1<int>* diag_status_fullht_real_p, V3<double>* diag_data_flat_real_p, V4<double>* diag_data_fullht_real_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_environment_fields_mod::environ_field_ptrs;
  using ukca_diagnostics_type_mod::dgroup_fullht_real;
  using ukca_tracers_mod::all_tracers;
  using ukca_ntp_mod::all_ntp;
  V1<int> current_time{current_time_p, 1};
  V3<double> r_theta_levels = rebase(r_theta_levels_v, 1, 1, 0);
  V3<double> r_rho_levels = rebase(r_rho_levels_v, 1, 1, 1);
  V1<int> previous_time{previous_time_p, 1};
  A1<double>& eta_theta_levels = cm_opt(eta_theta_levels_p);
  V1<int> diag_status_flat_real = diag_status_flat_real_p ? rebase(*diag_status_flat_real_p, 1) : V1<int>{};
  V1<int> diag_status_fullht_real = diag_status_fullht_real_p ? rebase(*diag_status_fullht_real_p, 1) : V1<int>{};
  V3<double> diag_data_flat_real = diag_data_flat_real_p ? rebase(*diag_data_flat_real_p, 1, 1, 1) : V3<double>{};
  V4<double> diag_data_fullht_real = diag_data_fullht_real_p ? rebase(*diag_data_fullht_real_p, 1, 1, 1, 1) : V4<double>{};
  const std::string routinename = "UKCA_STEP_3D_DOMAIN";
  [[maybe_unused]] int* error_code_ptr = nullptr;
  diagnostics_type diagnostics;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  error_code_ptr = &error_code;
  (*error_code_ptr) = 0;
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  set_diag_ptrs_3d_domain(error_code_ptr, ukca_config, diagnostics, diag_data_flat_real_p, diag_data_fullht_real_p, &(*error_message_p), &(*error_routine_p));
  if (((*error_code_ptr) <= 0)) {
    init_diag_status(diagnostics);
    tracer_copy_in_3d(error_code_ptr, tracer_data_parent, ukca_config.row_length, ukca_config.rows, ukca_config.model_levels, &(*error_message_p), &(*error_routine_p));
  }
  if (((*error_code_ptr) <= 0)) {
    ntp_copy_in_3d(error_code_ptr, ntp_data_parent, ukca_config.row_length, ukca_config.rows, ukca_config.model_levels, &(*error_message_p), &(*error_routine_p));
  }
  if (((*error_code_ptr) <= 0)) {
    ukca_main1(error_code_ptr, timestep_number, ptr(current_time), environ_field_ptrs.view(), r_theta_levels.view(), r_rho_levels.view(), diagnostics, all_tracers.view(), ptr(all_ntp), previous_time_p, eta_theta_levels_p, &(*error_message_p), &(*error_routine_p));
  }
  if (((*error_code_ptr) <= 0)) {
    tracer_copy_out_3d(ukca_config.row_length, ukca_config.rows, ukca_config.model_levels, tracer_data_parent);
    ntp_copy_out_3d(ukca_config.row_length, ukca_config.rows, ukca_config.model_levels, ntp_data_parent);
    if ((diag_status_flat_real_p != nullptr)) {
      throw std::runtime_error("ukca_step_3d_domain: lines 407-410 not ported (not run in the BOMEX reference)");
    }
  }
  if (((*error_code_ptr) <= 0)) {
    if ((diag_status_fullht_real_p != nullptr)) {
      output_diag_status(error_code_ptr, (*cm_tmp(dgroup_fullht_real)), diagnostics, diag_status_fullht_real.view(), &(*error_message_p), &(*error_routine_p));
    }
  }
  ntp_dealloc();
  tracer_dealloc();
  diag_status_dealloc(diagnostics);
  return;
}

}  // namespace lfric::physics::uk
