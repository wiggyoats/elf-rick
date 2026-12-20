// photol_step_control (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void photol_step_control(int* current_time_p, int x_dim, int y_dim, int z_dim, int jppj, V2<std::string>& ratj_data, V1<std::string>& ratj_varnames, int& error_code, A4<double>& photol_rates, V1<std::string>* envfield_names_in_p, V1<double>* envgroup_scalar_real_p, V3<int>* envgroup_flat_integer_p, V3<double>* envgroup_flat_real_p, V4<double>* envgroup_fullht_real_p, V4<double>* envgroup_fullht0_real_p, V5<double>* envgroup_fullhtphot_real_p, std::string* error_message_p, std::string* error_routine_p);
void deallocate_drv_fields();

}  // namespace lfric::physics::uk
