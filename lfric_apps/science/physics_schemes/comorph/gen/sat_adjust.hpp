// sat_adjust (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void sat_adjust(int n_points, lg l_update_q, float* pressure_p, float* temperature_p, float* q_vap_p, float* q_cl_p, float* cp_tot_p);

}  // namespace lfric::physics::cm
