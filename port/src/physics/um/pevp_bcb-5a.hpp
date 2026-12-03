// pevp_bcb-5a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void pevp_bcb(int npnts, int k, int* iccb_p, double* th_p, double* pk_p, double* q_p, double* qse_p, double* delp_p, double* rain_p, double* snow_p, double* dthbydt_p, double* dqbydt_p, double* exk_p, double timestep, double* cca_p);

}  // namespace lfric::physics
