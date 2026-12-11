// ukca_step_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_step_3d_domain(int timestep_number, int* current_time_p, A4<double>& tracer_data_parent, A4<double>& ntp_data_parent, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, int& error_code, int* previous_time_p, A1<double>* eta_theta_levels_p, V1<int>* diag_status_flat_real_p, V1<int>* diag_status_fullht_real_p, V3<double>* diag_data_flat_real_p, V4<double>* diag_data_fullht_real_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
