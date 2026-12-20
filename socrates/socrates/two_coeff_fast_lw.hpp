// two_coeff_fast_lw (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void two_coeff_fast_lw(int n_profile, int i_layer_first, int i_layer_last, lg l_ir_source_quad, double* tau_p, double* trans_p, double* source_coeff_p, int nd_profile, int nd_layer, int id_lt, int id_lb, int nd_source_coeff);

}  // namespace lfric::physics
