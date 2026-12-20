// ukca_solvecoagnucl_v (UKCA)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_solvecoagnucl_v(int nv, lg* mask_p, double* a_p, double* b_p, double* c_p, double* nd_p, double dtz, double* deln_p);

}  // namespace lfric::physics::uk
