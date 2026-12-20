// chg_phse-chgphs3c (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void chg_phse(int npnts, double* rain_p, double* snow_p, double* dthbydt_km1_p, double* exk_p, double* exkm1_p, double* delpkm1_p, double* the_k_p, double* the_km1_p, double timestep, double* cca_p, void* wtrac_conv_old_p);

}  // namespace lfric::physics
