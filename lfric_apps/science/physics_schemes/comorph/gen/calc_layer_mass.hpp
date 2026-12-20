// calc_layer_mass (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_layer_mass(int* lb_rho_p, int* ub_rho_p, double* rho_dry_p, int* lb_rs_p, int* ub_rs_p, double* r_surf_p, int* lb_h_p, int* ub_h_p, double* height_half_p, double* layer_mass_p);

}  // namespace lfric::physics::cm
