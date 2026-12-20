// calc_top_rad (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void calc_top_rad(int n_profile, double* tau_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* mu_v_p, double* flux_inc_down_p, double* radiance_p, int nd_profile, int nd_layer, int nd_direction, int nd_viewing_level);

}  // namespace lfric::physics
