// lsp_settle (UM large_scale_precipitation/lsp_settle.f90): droplet settling.
#pragma once

namespace lfric::physics {

// lsp_settle_mod: lsp_settle
void lsp_settle(int points, float one_over_tsi, float* q, float* qcl, float* t, float* droplet_flux,
                const bool* bland, const float* cfliq, const float* rho, const float* rhor, const float* corr2,
                float lcrcp, const float* dhi, const float* dhir, const float* n_drop_tpr, float* ptransfer_qcl,
                float* ptransfer_q);

}  // namespace lfric::physics
