// ukca_environment_check_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void check_environment(int& n_fld_present, int& n_fld_missing);

}  // namespace lfric::physics::uk
