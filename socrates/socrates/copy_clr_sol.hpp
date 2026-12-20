// copy_clr_sol (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void copy_clr_sol(int n_profile, int n_layer, int n_cloud_top, int n_direction, lg l_rescale, double* forward_scatter_clr_p, double* phase_fnc_solar_clr_p, double* forward_scatter_p, double* phase_fnc_solar_p, double* forward_scatter_clr_f_p, double* phase_fnc_solar_clr_f_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_direction);

}  // namespace lfric::physics
