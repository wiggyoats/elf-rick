// gauss_angle (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void gauss_angle(int n_profile, int n_layer, int n_order_gauss, double* tau_p, double* flux_inc_down_p, double* diff_planck_p, double* source_ground_p, double* albedo_surface_diff_p, double* flux_diffuse_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
