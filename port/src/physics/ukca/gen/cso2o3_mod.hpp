// cso2o3_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void cso2o3(double* ao2sr_p, double* ao3_p, double tempc, double tspo2, int jw, int jpwav);

}  // namespace lfric::physics::uk
