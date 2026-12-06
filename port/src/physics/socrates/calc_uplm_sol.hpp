// calc_uplm_sol (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void calc_uplm_sol(int n_profile, int ms_min, int ms_max, int* ia_sph_mm_p, int* ls_local_trunc_p, double* zen_0_p, double* uplm_sol_p, int nd_profile, int nd_max_order, int nd_sph_coeff);

}  // namespace lfric::physics
