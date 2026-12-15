// ukca_scenario_ctl_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_scenario_ctl(int n_boundary_vals, std::string* lbc_spec_p, int i_year, int i_day_number, double* lbc_mmr_p, lg perform_lumping);

}  // namespace lfric::physics::uk
