// get_molmass_mod (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

double get_molmass(std::string species_name);

}  // namespace lfric::physics::uk
