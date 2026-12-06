// lsp_update_precfrac (UM large_scale_precipitation/lsp_update_precfrac.f90): update of the prognostic
// precipitation fraction from the sub-areas' mass increments (i_homog_areas).
#pragma once

namespace lfric::physics {

// lsp_update_precfrac_mod: lsp_update_precfrac
void lsp_update_precfrac(int points, const float* rain_liq, const float* rain_mix, const float* rain_ice,
                         const float* rain_clear, const float* rain_new, const float* dqprec_liq,
                         const float* dqprec_mix, const float* dqprec_ice, const float* dqprec_clear,
                         const float* dqprec_new, const float* qrain, const float* qgraup, float* precfrac_k);

}  // namespace lfric::physics
