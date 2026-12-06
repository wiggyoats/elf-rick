// set_dqsatdt (CoMorph)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"

namespace lfric::physics::cm {

void set_dqsatdt_liq(int n_points, float* temperature_p, float* qsat_p, float* dqsatdt_p);
void set_dqsatdt_ice(int n_points, float* temperature_p, float* qsat_p, float* dqsatdt_p);

}  // namespace lfric::physics::cm
