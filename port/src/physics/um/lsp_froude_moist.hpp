// lsp_froude_moist (UM large_scale_precipitation/lsp_froude_moist.f90): orographic blocking height.
#pragma once

namespace lfric::physics {

// lsp_froude_moist_mod: lsp_froude_moist. u, v, theta, rho_levels, theta_levels are (points,levels).
void lsp_froude_moist(int levels, int points, const double* u, const double* v, const double* theta,
                      const double* rho_levels, const double* theta_levels, double* hmteff, double* zb);

}  // namespace lfric::physics
