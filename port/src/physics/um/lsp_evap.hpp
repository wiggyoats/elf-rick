// lsp_evap (UM large_scale_precipitation/lsp_evap.f90): evaporation of rain.
#pragma once

namespace lfric::physics {

// lsp_evap_mod: lsp_evap
void lsp_evap(int points, float timestep, const float* p, float* q, float* qrain, float* t, const float* qgraup,
              const float* q_ice, const float* q_clear, float* rainfrac, float* rain_liq, float* rain_mix,
              float* rain_ice, float* rain_clear, const float* rho, const float* corr, const float* corr2,
              const float* rocor, const float* dhir, float lcrcp, const float* lheat_correc_liq, const float* qsl,
              const float* esw, const float* rain_nofall, float* ptransfer, float* rftransfer, float one_over_tsi,
              float* dqprec_ice, float* dqprec_clear, float* precfrac_k);

}  // namespace lfric::physics
