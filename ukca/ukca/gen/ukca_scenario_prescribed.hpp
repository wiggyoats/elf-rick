// ukca_scenario_prescribed (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_scenario_prescribed(int n_lbc_specs, std::string* lbc_specs_p, double* lbc_mmr_p, lg perform_lumping);

}  // namespace lfric::physics::uk
