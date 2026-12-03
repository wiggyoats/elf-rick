// water_loading_mod-6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void water_loading(int npnts, double* qclek_p, double* qcfek_p, double* qclpk_p, double* qcfpk_p, double* watldek_p, double* watldpk_p, int* idx_p, int ni);

}  // namespace lfric::physics
