// thp_det_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void thp_det_6a(int npnts, double* exkp1_p, double* pkp1_p, double* thekp1_p, double* qekp1_p, double* watldekp1_p, double* watldpkp1_p, double* xsbmin_p, lg* bwkp1_p, lg* bgmkp1_p, double* qpkp1_p, double* thpkp1_p, int* idx_p, int ni);

}  // namespace lfric::physics
