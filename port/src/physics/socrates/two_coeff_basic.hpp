// two_coeff_basic (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void two_coeff_basic(int& ierr, int n_profile, int i_layer_first, int i_layer_last, int i_2stream, double* asymmetry_p, double* omega_p, double* sum_p, double* diff_p, int nd_profile, int id_lt, int id_lb);

}  // namespace lfric::physics
