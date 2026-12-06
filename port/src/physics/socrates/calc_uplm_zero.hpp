// calc_uplm_zero (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void calc_uplm_zero(int ms_min, int ms_max, int* ia_sph_mm_p, int* ls_local_trunc_p, double* uplm_zero_p, int nd_max_order, int nd_sph_coeff);

}  // namespace lfric::physics
