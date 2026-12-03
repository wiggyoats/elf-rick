// lift_undil_par_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void lift_undil_par_6a(int npnts, double* pkp1_p, double* exkp1_p, double* thpk_p, double* qpk_p, double* frezkp1_p, lg* bwkp1_p, double* thpkp1_p, double* qpkp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
