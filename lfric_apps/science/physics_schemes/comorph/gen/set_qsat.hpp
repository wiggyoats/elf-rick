// set_qsat (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_qsat_liq(int n_points, float* temperature_p, float* pressure_p, float* qsat_p);
void set_qsat_ice(int n_points, float* temperature_p, float* pressure_p, float* qsat_p);

}  // namespace lfric::physics::cm
