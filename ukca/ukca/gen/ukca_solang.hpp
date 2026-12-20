// ukca_solang (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_solang(double sindec, double t, double dt, double eqt, double* sinlat_p, double* coslat_p, double* longit_p, int k, double* cosz_p);

}  // namespace lfric::physics::uk
