// ukca_error_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void error_report(int i_error_method, int* error_code_ptr, std::string msg_in, std::string locn_in, std::string* msg_out_p, std::string* locn_out_p);

}  // namespace lfric::physics::uk
