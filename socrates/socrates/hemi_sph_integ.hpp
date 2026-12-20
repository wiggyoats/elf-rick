// hemi_sph_integ (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void hemi_sph_integ(int ls_trunc, int ms, double* uplm_zero_p, double* kappa_p, int nd_max_order);

}  // namespace lfric::physics
