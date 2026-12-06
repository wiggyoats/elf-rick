// cg_kappa_ms (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void cg_kappa_ms(int ms, int ls_trunc, int ls_brdf_trunc, double* cg_coeff_p, double* kappa_p, double* cgk_p, int nd_max_order, int nd_brdf_trunc);

}  // namespace lfric::physics
