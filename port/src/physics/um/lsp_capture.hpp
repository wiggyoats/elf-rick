// lsp_capture (UM large_scale_precipitation/lsp_capture.f90): capture of ice by rain.
#pragma once

namespace lfric::physics {

// lsp_capture_mod: lsp_capture
void lsp_capture(int points, float timestep, float* qcf, float* qrain, float* qgraup, float* t, const float* cficei,
                 float* rainfrac, float* rain_liq, float* rain_mix, float* rain_ice, float* rain_clear,
                 const float* rho, const float* rhor, float m0, const float* tcg, const float* tcgi,
                 const float* corr, const float* dhir, const float* ice_nofall, const float* rain_nofall, float lfrcp,
                 int ice_type, bool l_psd, float* ptransfer, float one_over_tsi, const bool* l_use_agg_vt,
                 float* dqprec_mix, float* dqprec_ice, float* precfrac_k);

}  // namespace lfric::physics
