// flx_init-flxini6a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void flx_init_6a(int npnts, int kct, int* iccb_p, int* icct_p, double* flx_p, double* flx_dd_k_p, lg* bddi_p, double* flx_strt_p);

}  // namespace lfric::physics
