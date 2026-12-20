// calc_turb_parcel (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_turb_parcel(int n_points, int n_points_super, cmpr_type& cmpr_init, int k, float* grid_km1_p, float* grid_kmh_p, float* grid_k_p, float* grid_kph_p, float* grid_kp1_p, float* fields_km1_p, float* fields_k_p, float* fields_kp1_p, float* turb_kmh_p, float* turb_kph_p, float* turb_pert_k_p);

}  // namespace lfric::physics::cm
