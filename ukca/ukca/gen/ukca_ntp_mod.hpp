// ukca_ntp_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ntp_init();
void ukca_get_ntp_varlist(V1<std::string>& ntp_varnames_ptr, int& error_code, std::string* error_message_p, std::string* error_routine_p);
void add_ntp_item(std::string varname);
void ntp_copy_in_3d(int* error_code_ptr, A4<double>& ntp_data, int row_length, int rows, int model_levels, std::string* error_message_p, std::string* error_routine_p);
void ntp_copy_out_3d(int row_length, int rows, int model_levels, A4<double>& ntp_data);
void ntp_dealloc();
lg ntp_req(std::string varname);
int name2ntpindex(std::string varname);

}  // namespace lfric::physics::uk
