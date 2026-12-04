// solver_homogen_direct (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void solver_homogen_direct(int n_profile, int n_layer, double* trans_p, double* reflect_p, double* s_down_p, double* s_up_p, double* diffuse_albedo_p, double* flux_inc_down_p, double* source_ground_p, double* flux_total_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
