// ukca_scenario_common (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_set_lbc_index(int n_lbc, std::string* lbc_spec_p);
void ukca_lump_lbcs(int n_spc, double* full_lbc_p);
void ukca_set_lbc_mmr(int n_bdy_vals, double* lbc_mmr_p);

}  // namespace lfric::physics::uk
