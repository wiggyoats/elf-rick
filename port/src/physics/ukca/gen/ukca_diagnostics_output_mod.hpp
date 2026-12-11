// ukca_diagnostics_output_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void init_diag_status(diagnostics_type& diagnostics);
void output_diag_status(int* error_code_ptr, int& group, diagnostics_type& diagnostics, V1<int> status_flags_v, std::string* error_message_p, std::string* error_routine_p);
void diag_status_dealloc(diagnostics_type& diagnostics);

}  // namespace lfric::physics::uk
