// lsp_moments (UM large_scale_precipitation/lsp_moments.f90): moments of the ice PSD.
#pragma once

namespace lfric::physics {

// lsp_moments_64b (the real_64 specific of the lsp_moments interface).
void lsp_moments(int points, const double* rho, const double* t, const double* qcf, const double* cficei,
                 double n_out, double* moment_out);

}  // namespace lfric::physics
