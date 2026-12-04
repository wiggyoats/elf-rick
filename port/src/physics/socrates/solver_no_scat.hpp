// solver_no_scat (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void solver_no_scat(int n_profile, int n_layer, double* trans_p, double* s_down_p, double* s_up_p, double* diffuse_albedo_p, double* flux_inc_down_p, double* d_planck_flux_surface_p, double* flux_total_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
