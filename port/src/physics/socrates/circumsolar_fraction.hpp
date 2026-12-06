// circumsolar_fraction (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void circumsolar_fraction(int n_profile, int* indx_p, double half_angle, double* asymmetry_factor_p, double* forward_scatter_csr_p, int nd_profile);

}  // namespace lfric::physics
