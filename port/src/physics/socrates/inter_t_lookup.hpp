// inter_t_lookup (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void inter_t_lookup(int nd_profile, int nd_layer, int nd_t_lookup_cont, int n_profile, int n_layer, double* t_p, double* t_lookup_cont_p, double* wt_ct_p, int* jt_ct_p);

}  // namespace lfric::physics
