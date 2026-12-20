// ukca_cdnc_jones_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_cdnc_jones(int nbox, double act, double* drydp_p, double* nd_p, glomap_variables_type& glomap_variables_local, double* ccn_1_p, double* cdnc_p);

}  // namespace lfric::physics::uk
