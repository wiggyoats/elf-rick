// ukca_diagnostics_set_ptrs_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void set_diag_ptrs_3d_domain(int* error_code_ptr, ukca_config_spec_type& ukca_config, diagnostics_type& diagnostics, V3<double>* data_flat_real_p, V4<double>* data_fullht_real_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
