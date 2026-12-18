// fastjx_set_aer (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_set_aer(int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
