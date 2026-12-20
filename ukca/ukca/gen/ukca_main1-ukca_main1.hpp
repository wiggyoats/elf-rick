// ukca_main1-ukca_main1 (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_main1(int* error_code_ptr, int timestep_number, int* current_time_p, V1<env_field_ptrs_type> environ_ptrs_v, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, diagnostics_type& diagnostics, V4<double> all_tracers_v, ntp_type* all_ntp_p, int* previous_time_p, A1<double>* eta_theta_levels_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
