// set_l_within_bl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void set_l_within_bl(cmpr_type& cmpr, int k, int* lb_h_p, int* ub_h_p, double* height_half_p, int* lb_t_p, int* ub_t_p, double* z_bl_top_p, lg* l_within_bl_p);

}  // namespace lfric::physics::cm
