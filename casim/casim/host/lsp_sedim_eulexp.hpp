// Host interface: the UM routine CASIM's sedimentation calls when it runs inside the UM (lsp_sedim_eulexp_mod, from
// large_scale_precipitation). Declared here, defined by the host model: lfric_apps
// (science/physics_schemes/um/lsp_sedim_eulexp.cpp).
#pragma once

namespace lfric::physics {

void lsp_sedim_eulexp(int points, float m0, const float* dhi, const float* dhir, const float* rho, const float* rhor,
                      const float* flux_fromabove, float* fallspeed_thislayer, float* mixratio_thislayer,
                      float* fallspeed_fromabove, float* total_flux_out);

}  // namespace lfric::physics
