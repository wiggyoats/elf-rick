// bm_entrain_parcel (UM large_scale_cloud/bm_entrain_parcel.f90): properties of parcels entrained from below and
// above (bimodal cloud scheme, bm_ez_opt entpar).
#pragma once

namespace lfric::physics {

// 3-D arrays are (i,1,k): element (i,k) at [(i-1) + row_length*(k-1)]; the 2-D ones are (i) at [i-1].
void bm_entrain_parcel(int row_length, int nlevels, const double* zh, const double* zhsc, const double* dzh,
                       const double* bl_type_7, const double* z_theta, const double* bl_w_var,
                       const double* tau_dec_bm, const double* tau_hom_bm, const double* mix_len_bm,
                       const double* tl_in, const double* qt_in, double* tl_below, double* qt_below,
                       double* wvar_below, double* tau_dec_below, double* tau_hom_below, double* dtldz_below,
                       double* dqtdz_below, double* tl_above, double* qt_above, double* wvar_above,
                       double* tau_dec_above, double* tau_hom_above, double* dtldz_above, double* dqtdz_above);

}  // namespace lfric::physics
