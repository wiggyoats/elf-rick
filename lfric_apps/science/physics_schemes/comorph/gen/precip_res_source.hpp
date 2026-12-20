// precip_res_source (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void precip_res_source(int n_points, int n_points_src_super, int n_points_res_super, lg l_fall_in, float* dt_over_rhod_lz_p, float* massflux_d_p, float* flux_cond_p, float* src_air_fields_p, float* res_source_fields_p);

}  // namespace lfric::physics::cm
