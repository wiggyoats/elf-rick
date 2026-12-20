// lat_heat_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void lat_heat_incr(int n_points, int nc, int i_phase_change, float* cp_tot_p, float* temperature_p, int* index_ic_p, float* dq_cmpr_p, float* dq_p);
void set_l_con(int n_points, float* temperature_p, float* l_con_p);
void set_l_sub(int n_points, float* temperature_p, float* l_sub_p);
void set_l_fus(int n_points, float* temperature_p, float* l_fus_p);

}  // namespace lfric::physics::cm
