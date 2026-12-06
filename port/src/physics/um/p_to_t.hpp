// p_to_t (UM)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void p_to_t(int row_length, int rows, int halo_i, int halo_j, int halo_i_data, int halo_j_data, int levels, double* r_theta_levels_p, double* r_rho_levels_p, double* field_in_p, double* field_out_p);

}  // namespace lfric::physics
