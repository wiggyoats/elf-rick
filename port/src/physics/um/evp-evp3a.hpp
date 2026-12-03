// evp-evp3a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void evp(int npnts, int iphase, lg* bevap_p, double area_fac, double* precip_p, double* tevp_p, double* cca_p, double* rho_p, double* delq_p, double* delpkm1_p, double* pkm1_p, double* evap_p, lg* full_evap_p);

}  // namespace lfric::physics
