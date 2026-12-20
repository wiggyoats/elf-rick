// ukca_vapour (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_vapour(int nbox, double* t_p, double* pmid_p, double* s_p, double* rp_p, double* wts_p, double* rhosol_strat_p);

}  // namespace lfric::physics::uk
