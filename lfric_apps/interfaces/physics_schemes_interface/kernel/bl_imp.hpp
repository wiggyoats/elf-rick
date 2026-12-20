// bl_imp_kernel_mod (lfric_atm).
#pragma once
#include <cstdint>

namespace lfric::physics {

void bl_imp_code(int32_t nlayers, int32_t seg_len, int32_t loop, const double* theta_in_wth,
                 const double* exner_in_wth, const double* m_v_n, const double* m_cl_n, const double* m_cf_n,
                 const double* theta_latest, const double* height_w3, const double* height_wth, const double* m_v,
                 const double* m_cl, const double* m_cf, const double* dtrdz_tq_bl, const double* rdz_tq_bl,
                 const int32_t* blend_height_tq, const int32_t* bl_type_ind, const double* rhokh_bl,
                 double* moist_flux_bl, double* heat_flux_bl, double* dqw_wth, double* dtl_wth, double* dqw_nt_wth,
                 double* dtl_nt_wth, double* qw_wth, double* tl_wth, double* ct_ctq_wth, double* dqw1_2d,
                 double* dtl1_2d, double* ct_ctq1_2d, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                 int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3, int32_t ndf_2d, int32_t undf_2d,
                 const int32_t* map_2d, int32_t ndf_bl, int32_t undf_bl, const int32_t* map_bl);

}  // namespace lfric::physics
