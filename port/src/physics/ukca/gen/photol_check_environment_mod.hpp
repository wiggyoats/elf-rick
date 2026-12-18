// photol_check_environment_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void check_envgroup_scalar_real(V1<double> flds_in_v, std::string group_name, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p);
void check_envgroup_flat_integer(V3<int> flds_in_v, std::string group_name, int dim_x, int dim_y, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p);
void check_envgroup_flat_real(V3<double> flds_in_v, std::string group_name, int dim_x, int dim_y, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p);
void check_envgroup_fullht_real(V4<double> flds_in_v, std::string group_name, int dim_x, int dim_y, int dim_z, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p);
void check_envgroup_fullhtphot_real(V5<double> flds_in_v, std::string group_name, int dim_x, int dim_y, int dim_z, int jppj, int* error_code_ptr, lg& l_fields_this_group, std::string* error_message_p, std::string* error_routine_p);
void check_env_fields_list(V1<std::string> envfield_names_in_v, int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
