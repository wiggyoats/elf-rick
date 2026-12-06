// sol_scat_cos (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void sol_scat_cos(int n_profile, int n_direction, double* mu_0_p, double* direction_p, double* cos_sol_view_p, int nd_profile, int nd_direction);

}  // namespace lfric::physics
