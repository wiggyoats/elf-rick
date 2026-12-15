// photol_environment_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void photol_get_environ_varlist(int& errcode, V1<std::string>* varnames_scalar_real_ptr_p, V1<std::string>* varnames_flat_integer_ptr_p, V1<std::string>* varnames_flat_real_ptr_p, V1<std::string>* varnames_fullht_real_ptr_p, V1<std::string>* varnames_fullht0_real_ptr_p, V1<std::string>* varnames_fullhtphot_real_ptr_p, std::string* error_message_p, std::string* error_routine_p);
void photol_init_environ_req(int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p);
void set_fldgroup_varlist(int fld_group, A1<std::string>& fldnames);
void photol_clear_environ_req();
void register_env_field(int& n, std::string fieldname, int field_group);
void photol_print_environ_list();

}  // namespace lfric::physics::uk
