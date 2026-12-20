// calc_init_mass (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_init_mass(int n_points, int nc, int* index_ic_p, int n_conv_types, int i_region, int* i_next_p, int* i_sat_p, float* sublevs_p, float* layer_mass_k_p, float* next_height_p, float* virt_temp_next_cmpr_p, float* frac_r_t_p, float* init_mass_t_p, float* nsq_p);

}  // namespace lfric::physics::cm
