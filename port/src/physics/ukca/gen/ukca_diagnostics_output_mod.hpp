// ukca_diagnostics_output_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void init_diag_status(diagnostics_type& diagnostics);
void output_diag_status(int* error_code_ptr, int& group, diagnostics_type& diagnostics, V1<int> status_flags_v, std::string* error_message_p, std::string* error_routine_p);
void diag_status_dealloc(diagnostics_type& diagnostics);
void update_skipped_diag_flags(diagnostics_type& diagnostics);
void update_diagnostics_2d_real(int* error_code_ptr, std::string diag_name, V2<double> field_v, diagnostics_type& diagnostics, int* i_diag_req_p, std::string* error_message_p, std::string* error_routine_p);
void seek_active_requests(std::string diag_name, diagnostics_type& diagnostics, lg* l_check_group_p, int* i_diag_req_p, lg& l_active_requests);

}  // namespace lfric::physics::uk
