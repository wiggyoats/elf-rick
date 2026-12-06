// gas_optical_properties (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void gas_optical_properties(int n_profile, int n_layer, int n_abs, int n_k_term_inner, int* i_abs_pointer_p, double* k_layer_p, double* k_gas_abs_p, int nd_profile, int nd_layer, int nd_abs, int nd_k_term_inner);

}  // namespace lfric::physics
