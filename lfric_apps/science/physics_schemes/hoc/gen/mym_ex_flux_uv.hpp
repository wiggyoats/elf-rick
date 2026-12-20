// mym_ex_flux_uv (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void mym_ex_flux_uv(array_dims& dimsi, array_dims& dimsi_s, array_dims& dimso, int bl_levels, double* rdz_u_v_p, double* rhokm_u_v_p, double* rhogamuv_uv_p, double* u_v_p, double* tau_xy_fd_uv_p, double* tau_x_y_p, double* tau_grad_p, double* tau_count_grad_p);

}  // namespace lfric::physics::hoc
