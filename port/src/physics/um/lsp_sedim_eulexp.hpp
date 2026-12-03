// lsp_sedim_eulexp (UM large_scale_precipitation/lsp_sedim_eulexp.f90): sedimentation.
#pragma once

namespace lfric::physics {

// lsp_sedim_eulexp_mod: lsp_sedim_eulexp
void lsp_sedim_eulexp(int points, float m0, const float* dhi, const float* dhir, const float* rho, const float* rhor,
                      const float* flux_fromabove, float* fallspeed_thislayer, float* mixratio_thislayer,
                      float* fallspeed_fromabove, float* total_flux_out);

}  // namespace lfric::physics
