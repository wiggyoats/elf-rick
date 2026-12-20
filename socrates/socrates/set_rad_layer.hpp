// set_rad_layer (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_rad_layer(int& ierr, int n_layer, int n_viewing_level, double* viewing_level_p, int* i_rad_layer_p, double* frac_rad_layer_p, int nd_viewing_level);

}  // namespace lfric::physics
