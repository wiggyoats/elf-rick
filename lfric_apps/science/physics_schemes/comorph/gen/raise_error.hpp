// raise_error (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void raise_fatal(std::string routinename_in, std::string error_message);

}  // namespace lfric::physics::cm
