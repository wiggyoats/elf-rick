// lsp_nucleation (UM large_scale_precipitation/lsp_nucleation.f90): homogeneous and heterogeneous freezing.
#pragma once

namespace lfric::physics {

// lsp_nucleation_mod: lsp_nucleation
void lsp_nucleation(int points, float timestep, float* q, float* qcl, const float* tnuc_new, float* qrain,
                    float* qcf, float* qgraup, float* t, const float* qs, const float* qsl, const float* cfliq,
                    const float* area_liq, const float* area_mix, float* cf, float* cfl, float* cff,
                    float* rainfrac, const float* rain_liq, const float* rain_mix, const float* rain_ice,
                    const float* rain_clear, const float* rainfraci, const float* rho, const float* rhor,
                    const float* lheat_correc_ice, const float* corr, const float* dhir, const float* rain_nofall,
                    float lfrcp, float lsrcp, float* hettransfer, float* hettransfer2, float* homtransfer,
                    float* homtransfer2, float one_over_tsi, float* cftransfer, float* cfltransfer,
                    float* cfftransfer, float* rf_transfer_diag, float* dqprec_liq, float* dqprec_mix,
                    float* dqprec_ice, float* dqprec_clear);

}  // namespace lfric::physics
