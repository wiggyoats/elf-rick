// lsp_combine_precfrac (UM large_scale_precipitation/lsp_combine_precfrac.f90): effective precipitation
// fraction of two combined precipitation masses.
#pragma once

namespace lfric::physics {

// lsp_combine_precfrac_mod: lsp_combine_precfrac (frac1 is updated)
void lsp_combine_precfrac(int points, const float* mass1, const float* mass2, float* frac1, const float* frac2);

}  // namespace lfric::physics
