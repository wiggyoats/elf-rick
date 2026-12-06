#pragma once
#include <cstdint>

namespace lfric::physics {

// bm_kernel_mod: bm_code (arguments as the Fortran). sskew_bm, svar_bm and svar_tb may be null (empty_real_data).
void bm_code(int32_t nlayers, int32_t seg_len, const double* theta_in_wth, const double* exner_in_w3,
             const double* exner_in_wth, const double* dsldzm, const double* mix_len_bm, const double* wvar,
             const double* tau_dec_bm, const double* tau_hom_bm, const double* tau_mph_bm, const double* height_wth,
             const double* gradrinr, const double* zh, const double* zhsc, const double* inv_depth,
             const int32_t* bl_type_ind, double* m_v, double* m_cl, const double* m_cf, double* cf_area,
             double* cf_ice, double* cf_liq, double* cf_bulk, double* theta_inc, double* sskew_bm, double* svar_bm,
             double* svar_tb, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth, int32_t ndf_w3,
             int32_t undf_w3, const int32_t* map_w3, int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d,
             int32_t ndf_bl, int32_t undf_bl, const int32_t* map_bl);

}  // namespace lfric::physics
