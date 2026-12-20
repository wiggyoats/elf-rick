// acsno_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void acsno(double angle, double p, double vc, double* ano_p);

}  // namespace lfric::physics::uk
