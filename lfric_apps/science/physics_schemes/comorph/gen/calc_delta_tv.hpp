// calc_delta_tv (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void calc_delta_tv(lg l_kpdk, cmpr_type& cmpr, int k, int k_next, int dk, int ij_first, int ij_last, double* virt_temp_p, double* layer_mass_p, grid_type& grid, fields_type& fields, float* delta_tv_p);

}  // namespace lfric::physics::cm
