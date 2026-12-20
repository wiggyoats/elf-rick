// mym_diff_matcoef (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_diff_matcoef(int bl_levels, double coef, double* z_uv_p, double* z_tq_p, double* dfm_p, double* aa_p, double* bb_p, double* cc_p);

}  // namespace lfric::physics::hoc
