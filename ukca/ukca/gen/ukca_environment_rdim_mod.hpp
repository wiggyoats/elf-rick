// ukca_environment_rdim_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void set_env_2d_from_0d_real(std::string varname, int i_field, double field_data, int& error_code);

}  // namespace lfric::physics::uk
