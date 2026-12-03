// lsp_capture (UM large_scale_precipitation/lsp_capture.f90): capture of ice by rain.
#pragma once

namespace lfric::physics {

// lsp_capture_mod: lsp_capture
void lsp_capture(int points, float timestep, const float* qcf, const float* qrain, const float* qgraup,
                 const float* t, const float* cficei, const float* rainfrac, const float* rain_liq,
                 const float* rain_mix, const float* rain_ice, const float* rain_clear, const float* rho,
                 const float* rhor, float m0, const float* tcg, const float* tcgi, const float* corr,
                 const float* dhir, const float* ice_nofall, const float* rain_nofall, float lfrcp, int ice_type,
                 bool l_psd, float* ptransfer, float one_over_tsi, const bool* l_use_agg_vt);

}  // namespace lfric::physics
