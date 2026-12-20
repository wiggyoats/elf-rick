// asad_findreaction (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

int asad_findreaction(std::string react1, std::string react2, std::string* products_p, int np, std::string* reactions_p, int* idx_in_p, int nr, int ns);

}  // namespace lfric::physics::uk
