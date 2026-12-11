// ukca_tracers_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void init_tracer_req(ukca_config_spec_type& config, std::string* advt_p, int& error_code, std::string* error_message_p, std::string* error_routine_p);
void ukca_get_tracer_varlist(V1<std::string>& varnames_ptr, int& error_code, std::string* error_message_p, std::string* error_routine_p);
void clear_tracer_req();
void tracer_copy_in_3d(int* error_code_ptr, A4<double>& tracer_data, int row_length, int rows, int model_levels, std::string* error_message_p, std::string* error_routine_p);
void tracer_copy_out_3d(int row_length, int rows, int model_levels, A4<double>& tracer_data);
void tracer_dealloc();

}  // namespace lfric::physics::uk
