// thetar_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void thetar_6a(int npnts, double* exk_p, double* exkp1_p, double* pk_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qpk_p, double* watldek_p, double* watldekp1_p, double* watldpk_p, double* watldpkp1_p, lg* bwk_p, lg* bgmk_p, double* thrk_p, double* qrk_p, int* idx_p, int ni);

}  // namespace lfric::physics
