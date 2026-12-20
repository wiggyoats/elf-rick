// ukca_environment_fields_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void clear_land_only_fields();
void locate_land_points();

}  // namespace lfric::physics::uk
