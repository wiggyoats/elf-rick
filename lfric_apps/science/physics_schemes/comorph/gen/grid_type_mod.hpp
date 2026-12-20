// grid_type_mod (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void grid_nullify(grid_type& grid);
void grid_check_bad_values(grid_type& grid, std::string where_string);
void grid_compress(grid_type& grid, cmpr_type& cmpr, int* k_p, V2<float>* grid_k_super_p, int* k_half_p, V2<float>* grid_half_super_p);

}  // namespace lfric::physics::cm
