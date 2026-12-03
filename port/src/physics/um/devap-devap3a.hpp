// devap-devap3a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void devap(int npnts, lg* bddwt_km1_p, double* thdd_k_p, double* thdds_p, double* qdds_p, double* flx_dd_km1_p, double* exk_p, double* exkm1_p, double* qsatdd_p, double* delpkm1_p, double* cca_p, double* pkm1_p, double* thdd_km1_p, double* qdd_km1_p, double* rain_p, double* snow_p);

}  // namespace lfric::physics
