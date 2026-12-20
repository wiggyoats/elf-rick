// mym_calcphi (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_calcphi(int bl_levels, double* z_tq_p, double* r_mosurf_p, double* pmz_p, double* phh_p);

}  // namespace lfric::physics::hoc
