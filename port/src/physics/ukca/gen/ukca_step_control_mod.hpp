// ukca_step_control_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_step_control_3d_domain(int timestep_number, int* current_time_p, A4<double>& tracer_data, A4<double>& ntp_data, V3<double> r_theta_levels_v, V3<double> r_rho_levels_v, int& error_code, int* previous_time_p, A1<double>* envgroup_scalar_real_p, A2<double>* envgroup_land_real_p, A3<int>* envgroup_flat_integer_p, A3<double>* envgroup_landtile_real_p, A3<double>* envgroup_landpft_real_p, A3<double>* envgroup_flat_real_p, A3<double>* emissions_flat_p, A3<lg>* envgroup_landtile_logical_p, A3<lg>* envgroup_flat_logical_p, A4<double>* envgroup_flatpft_real_p, A4<double>* envgroup_fullht_real_p, A4<double>* envgroup_fullht0_real_p, A4<double>* envgroup_fullhtp1_real_p, A4<double>* envgroup_bllev_real_p, A4<double>* envgroup_entlev_real_p, A4<double>* emissions_fullht_p, A5<double>* envgroup_fullhtphot_real_p, V1<int>* diag_status_flat_real_p, V1<int>* diag_status_fullht_real_p, V3<double>* diag_data_flat_real_p, V4<double>* diag_data_fullht_real_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
