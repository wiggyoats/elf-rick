// rescale_phase_fnc (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void rescale_phase_fnc(int n_profile, int i_layer_first, int i_layer_last, int n_direction, double* cos_sol_view_p, int n_order_phase, double* phase_fnc_p, double* forward_scatter_p, double* forward_solar_p, lg l_rescale_solar_phf, int n_order_phase_solar, double* phase_fnc_solar_p, int nd_profile, int nd_radiance_profile, int nd_layer, int id_1, int nd_direction, int nd_max_order);

}  // namespace lfric::physics
