// det_rate_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void det_rate_6a(int npnts, double* exkp1_p, double* thek_p, double* thekp1_p, double* thpk_p, double* thpkp1_p, double* thrk_p, double* qek_p, double* qekp1_p, double* qpk_p, double* qpkp1_p, double* qrk_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, double* ekp14_p, double* ekp34_p, double* deltak_p, int* idx_p, int ni);

}  // namespace lfric::physics
