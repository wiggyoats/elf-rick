// pc2_bm_initiate (UM large_scale_cloud/pc2_bm_initiate.f90): PC2 initiation with the bimodal cloud scheme.
#pragma once

namespace lfric::physics {

// Arrays (i,1,k): element (i,k) at [(i-1) + row_length*(k-1)]; r_theta_levels is (i,0:nlevels), element (i,k) at
// [(i-1) + row_length*k]; cumulus, zlcl_mixed, zh, zhsc, dzh, bl_type_7 are (i). calculate_increments (l_calc_diag)
// and the mode diagnostics are not ported (it throws if set). The bm_ez_opt entpar option is not ported.
void pc2_bm_initiate(int row_length, const double* p_theta_levels, const bool* cumulus, const double* tgrad_bm,
                     const double* bl_w_var, const double* tau_dec_bm, const double* tau_hom_bm,
                     const double* tau_mph_bm, const double* ri_bm, const double* mix_len_bm, const double* zh,
                     const double* zhsc, const double* dzh, const double* bl_type_7, int nlevels,
                     const double* zlcl_mixed, const double* r_theta_levels, const double* z_theta, double* t,
                     double* cf, double* cfl, double* cff, double* q, double* qcl, const double* qcf, double* sskew,
                     double* svar_turb, double* svar_bm, bool l_calc_diag, bool l_mixing_ratio);

}  // namespace lfric::physics
