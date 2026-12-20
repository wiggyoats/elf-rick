// mym_simeq_solve_hepta (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_simeq_solve_hepta(double* dd_p, double* ee_p, double* ff_p, double* gg_p, double* aa_p, double* bb_p, double* cc_p, double* qq_p);

}  // namespace lfric::physics::hoc
