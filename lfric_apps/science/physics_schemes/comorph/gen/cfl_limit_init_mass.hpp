// cfl_limit_init_mass (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void cfl_limit_init_mass(int n_points, int nc, int* index_ic_p, int n_conv_types, float max_ent_frac, lg* l_within_bl_p, float* layer_mass_k_p, float* frac_r_k_p, float* init_mass_t_p);

}  // namespace lfric::physics::cm
