// interp_diag_conv_cloud_a (CoMorph)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"

namespace lfric::physics::cm {

void interp_diag_conv_cloud_a(int n_points, int n_points_res, int n_points_prev, int n_points_next, float* prev_height_p, float* next_height_p, float* sat_height_p, float* prev_cf_conv_p, float* next_cf_conv_p, float* prev_q_cl_conv_p, float* next_q_cl_conv_p, float* prev_q_cf_conv_p, float* next_q_cf_conv_p, float* par_prev_cloudfracs_p, float* par_next_cloudfracs_p, float* convcloud_p);

}  // namespace lfric::physics::cm
