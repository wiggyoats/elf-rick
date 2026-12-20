// eval_uplm (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void eval_uplm(int ms, int n_max_order, int n_direction, double* x_p, double* up_lm_p, int nd_direction);

}  // namespace lfric::physics
