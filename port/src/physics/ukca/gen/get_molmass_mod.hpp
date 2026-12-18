// get_molmass_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

double get_molmass(std::string species_name);

}  // namespace lfric::physics::uk
