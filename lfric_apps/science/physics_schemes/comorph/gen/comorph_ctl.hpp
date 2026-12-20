// comorph_ctl (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void comorph_ctl(lg l_tracer, int n_segments, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields_n, fields_type& fields_np1, comorph_diags_type& comorph_diags);

}  // namespace lfric::physics::cm
