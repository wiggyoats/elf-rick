// calc_cg_coeff (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void calc_cg_coeff(int ls_max_order, int* ia_sph_mm_p, int ms_min, int* ms_trunc_p, double* cg_coeff_p, int nd_max_order, int nd_sph_coeff);

}  // namespace lfric::physics
