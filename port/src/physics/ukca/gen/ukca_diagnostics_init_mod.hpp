// ukca_diagnostics_init_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void init_diagnostics(int* error_code_ptr, ukca_config_spec_type& ukca_config, V1<std::string> advt_v, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
