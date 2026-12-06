// single_scat_sol (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void single_scat_sol(int n_profile, int n_layer, int n_direction, double* direction_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, double* i_direct_p, double* mu_0_p, double* tau_p, double* omega_p, double* phase_fnc_solar_p, double* radiance_p, int nd_profile, int nd_radiance_profile, int nd_layer, int nd_direction, int nd_viewing_level);

}  // namespace lfric::physics
