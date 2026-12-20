// bm_cld (UM large_scale_cloud/bm_cld.f90): bimodal cloud scheme, cloud properties at the points to initiate.
#pragma once

namespace lfric::physics {

// Layer arrays (qsl_l ... dqtdz_l) are (i,1,3): element (i,kk) at [(i-1) + row_length*(kk-1)]; the 2-D arrays are
// (i,1) at [i-1]; indx holds the i of the `points` points. Only i_cld_vn = pc2 is ported (it throws otherwise).
void bm_cld(int row_length, const double* p_l, const double* qsl_l, const double* qsi_l, const double* q_l,
            const double* t_l, const double* inv_thm_l, const double* tdc_l, const double* inv_tmp_l,
            const double* wvar_l, const double* dtldz_l, const double* dqtdz_l, const double* ql_mean, double* qcl_f,
            const double* qcf_f, double* cfl_f, double* cff_f, double* cf_f, double* cfl_max, double* q_f,
            double* t_f, double* sskew, double* svar_turb, double* svar_bm, const int* indx, int points,
            bool l_mixing_ratio);

}  // namespace lfric::physics
