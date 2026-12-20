// calc_qvl_supersat (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_qvl_supersat(int n_points, int n_points_super, float* pressure_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* qvl_supersat_p, float* virt_temp_noliq_p, float* linear_qs_p);

}  // namespace lfric::physics::cm
