// ukca_calc_drydiam (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_calc_drydiam(int nbox, glomap_variables_type& glomap_variables_local, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, double* dvol_p);

}  // namespace lfric::physics::uk
