// set_matrix_pentadiagonal (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_matrix_pentadiagonal(int n_profile, int n_layer, double* trans_p, double* reflect_p, double* s_down_p, double* s_up_p, double* diffuse_albedo_p, double* flux_inc_down_p, double* source_ground_p, double* a5_p, double* b_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
