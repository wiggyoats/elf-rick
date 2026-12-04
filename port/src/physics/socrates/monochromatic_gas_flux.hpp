// monochromatic_gas_flux (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void monochromatic_gas_flux(int n_profile, int n_layer, double* tau_gas_p, int isolir, double* sec_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* diff_planck_p, double* d_planck_flux_surface_p, double* diffuse_albedo_p, double* direct_albedo_p, double diffusivity_factor, double* flux_direct_p, double* flux_diffuse_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
