// ex_flux_uv (UM boundary_layer/ex_flux_uv.f90): explicit stress profile.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// dimsi/dimso i_start..i_end = 1..n; u_v and tau_x_y etc. as in the Fortran
// (rdz_u_v, f_ngstress_uv are 2:bl_levels).
void ex_flux_uv(int n, int bl_levels, V2<double> u_v, V1<double> zhnl, V2<double> rdz_u_v, V2<double> rhokm_u_v,
                V2<double> f_ngstress_uv, V2<double> tau_xy_fd_uv, V2<double> tau_x_y, V2<double> tau_grad,
                V2<double> tau_non_grad);

}  // namespace lfric::physics
