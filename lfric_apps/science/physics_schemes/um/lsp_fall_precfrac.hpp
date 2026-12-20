// lsp_fall_precfrac (UM large_scale_precipitation/lsp_fall_precfrac.f90): precipitation fraction update
// for sedimentation.
#pragma once

namespace lfric::physics {

// lsp_fall_precfrac_mod: lsp_fall_precfrac
void lsp_fall_precfrac(int points, const float* qrain, const float* qgraup, const float* rainrate,
                       const float* grauprate, const float* dhi, const float* rhor, float* precfrac_k,
                       float* precfrac_fall);

}  // namespace lfric::physics
