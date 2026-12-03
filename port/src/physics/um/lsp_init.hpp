// lsp_init (UM large_scale_precipitation/lsp_init.f90): initialisation of the microphysics local arrays.
#pragma once

namespace lfric::physics {

// lsp_init_mod: lsp_init (real_lsprec = float arrays of length points)
void lsp_init(int points, float timestep, float timestep_mp, const float* t, const float* p, const float* cttemp,
              const float* deltaz, const float* rhodz_dry, const float* rhodz_moist, float* rho, float* rhor,
              float* dhi, float* dhir, const float* qcf, const float* qcf2, float* qrain, float* qgraup,
              float* rainrate, float* qcf_agg, float* qcf_cry, float* qcf_tot, float* frac_agg, float* qs,
              float* qsl, float* esi, float* esw, float* cf_transfer_diag, float* cfl_transfer_diag,
              float* cff_transfer_diag, float* rf_transfer_diag, float* snow_cry, float* snow_agg,
              float* snowt_cry, float* snowt_agg, float* rainratet, float* graupratet, float* lheat_correc_liq,
              float* lheat_correc_ice, float* corr, float* corr2, float* rocor, float* agg_nofall,
              float* cry_nofall, float* rain_nofall, float* graup_nofall, float* tcg, float* tcgi, float* tcgc,
              float* tcgci, float* tcgg, float* tcggi, const float* cficekeep, float* vm_cry, float* vm_agg,
              bool* l_use_agg_vt, float* vm_used, float* graut_psdep, float* graut_psacw, float* psacw_prev,
              float* rainfrac, const float* precfrac_k);

}  // namespace lfric::physics
