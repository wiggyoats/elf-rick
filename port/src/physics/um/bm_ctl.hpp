#pragma once

namespace lfric::physics {

// bm_ctl (UM large_scale_cloud/bm_ctl.f90): the bimodal cloud scheme, one row of row_length points.
// 2-D fields (i, k) are stored with i fastest (index (i-1) + row_length*(k-1)); zh, zhsc, dzh and bl_type_7 are
// per point. t, q, qcl, cfl, cff, cf, sskew, svar_turb, svar_bm and entzone are outputs (t and q are also inputs).
void bm_ctl(int row_length, const double* p_theta_levels, const double* tgrad_bm, const double* bl_w_var,
            const double* tau_dec_bm, const double* tau_hom_bm, const double* tau_mph_bm, const double* z_theta,
            const double* ri_bm, const double* mix_len_bm, const double* zh, const double* zhsc, const double* dzh,
            const double* bl_type_7, int levels, bool l_mixing_ratio, double* t, double* cf, double* q,
            const double* qcf, double* qcl, double* cfl, double* cff, double* sskew, double* svar_turb,
            double* svar_bm, double* entzone, bool l_calc_diag);

}  // namespace lfric::physics
