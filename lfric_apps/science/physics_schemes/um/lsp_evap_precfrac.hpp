// lsp_evap_precfrac (UM large_scale_precipitation/lsp_evap_precfrac.f90): update of the precipitation
// fraction for evaporation of rain.
#pragma once

namespace lfric::physics {

// lsp_evap_precfrac_mod: lsp_evap_precfrac (ix is 1-based: ix[1..npts])
void lsp_evap_precfrac(int points, int npts, const int* ix, bool l_qpr2, const float* rainfrac,
                       const float* rain_clear, const float* rain_ice, float* dqprec_clear, float* dqprec_ice,
                       const float* qpr, const float* qpr2, const float* dqpr, float* precfrac_k);

}  // namespace lfric::physics
