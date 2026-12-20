// mym_update_fields (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_update_fields(int bl_levels, double coef, double* z_uv_p, double* z_tq_p, double* dfm_p, double* prod_p, double* disp_coef_p, double* field_p);

}  // namespace lfric::physics::hoc
