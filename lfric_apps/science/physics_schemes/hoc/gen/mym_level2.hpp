// mym_level2 (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_level2(int bl_levels, double* dbdz_p, double* dvdzm_p, double* gm_p, double* gh_p, double* sm_p, double* sh_p);

}  // namespace lfric::physics::hoc
