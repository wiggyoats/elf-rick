// calc_rho_dry (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_rho_dry(int n_points, float* temperature_p, float* q_vap_p, float* pressure_p, float* rho_dry_p);

}  // namespace lfric::physics::cm
