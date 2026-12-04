// rescale_tau_omega (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void rescale_tau_omega(int n_profile, int i_layer_first, int i_layer_last, double* tau_p, double* omega_p, double* forward_scatter_p, int nd_profile, int nd_layer, int id_1);

}  // namespace lfric::physics
