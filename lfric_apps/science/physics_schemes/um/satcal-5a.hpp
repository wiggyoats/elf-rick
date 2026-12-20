// satcal-5a (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void satcal(int npnts, double* th_p, double* pk_p, double* exk_p, double* q_k_p, double* the_k_p, double* qse_k_p, double* qs_p, double* thdds_p);

}  // namespace lfric::physics
