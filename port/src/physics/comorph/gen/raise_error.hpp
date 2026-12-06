// raise_error (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void raise_fatal(std::string routinename_in, std::string error_message);

}  // namespace lfric::physics::cm
