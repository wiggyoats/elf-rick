// crs_frzl-crsfrz3c (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void crs_frzl(int npnts, lg* bddwt_km1_p, double* exk_p, double* exkm1_p, double* flx_dd_km1_p, double* thdd_k_p, double* thdd_km1_p, double* rain_p, double* snow_p, void* wtrac_conv_old_p);

}  // namespace lfric::physics
