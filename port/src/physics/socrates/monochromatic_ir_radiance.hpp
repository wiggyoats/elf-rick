// monochromatic_ir_radiance (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void monochromatic_ir_radiance(int n_profile, int n_layer, double* tau_p, double* rad_inc_down_p, double* diff_planck_p, double* source_ground_p, double* albedo_surface_diff_p, double secant_ray, double* radiance_p, int nd_profile, int nd_layer);

}  // namespace lfric::physics
