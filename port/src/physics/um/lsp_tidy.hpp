// lsp_tidy (UM large_scale_precipitation/lsp_tidy.f90): tidying up after the microphysics.
#pragma once

namespace lfric::physics {

// lsp_tidy_mod: lsp_tidy
void lsp_tidy(int points, float one_over_tsi, float* q, const float* qcl, float* qcf, float* qcf2, float* qrain,
              const float* qgraup, float* t, const float* area_liq, const float* area_mix, const float* area_ice,
              const float* cfice, const float* cficei, float* cf, float* cfl, float* cff, float* rainfrac,
              float* rain_liq, float* rain_mix, float* rain_ice, float* rain_clear, const float* q_ice,
              const float* qs, const float* qsl, float* snow_agg, float* snow_cry, float* rainrate,
              const float* grauprate, const float* rho, const float* rhor, const float* p, float* cttemp,
              const float* dhi, const float* dhir, float* frac_ice_fall, float lcrcp, float lfrcp, float lsrcp,
              float* psdep, float* pidep, float* psmlt, float* pimlt, float* prevp, float* cftransfer,
              float* cfltransfer, float* cfftransfer, float* rftransfer, float* precfrac_k, float* precfrac_fall);

}  // namespace lfric::physics
