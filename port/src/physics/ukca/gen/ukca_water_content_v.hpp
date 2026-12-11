// ukca_water_content_v (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_water_content_v(int nv, lg* mask_p, double* cl_p, double* rh_p, lg* ions_p, double* wc_p);

}  // namespace lfric::physics::uk
