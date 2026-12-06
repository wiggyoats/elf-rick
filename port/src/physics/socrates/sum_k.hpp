// sum_k (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void sum_k(int& ierr, int n_profile, int n_layer, int n_abs_esft, double* k_abs_layer_p, double* w_abs_esft_p, int n_add_esft, double* k_add_layer_p, double* w_add_esft_p, int nd_profile, int nd_layer, int nd_k_term, int nd_k_term_add);

}  // namespace lfric::physics
