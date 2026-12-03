#pragma once
#include <cstdint>

namespace lfric::physics {

// bm_tau_kernel_mod: bm_tau_code (arguments as the Fortran).
void bm_tau_code(int32_t nlayers, int32_t seg_len, const double* m_v, const double* theta_in_wth,
                 const double* exner_in_wth, const double* m_ci, const double* m_s, const double* ns_mphys,
                 const double* ni_mphys, const double* cf_ice, const double* wvar, const double* mix_len_bm,
                 const double* lmix_bl, const double* rho_in_wth, const double* wetrho_in_wth,
                 double* tau_dec_bm, double* tau_hom_bm, double* tau_mph_bm, int32_t ndf_wth, int32_t undf_wth,
                 const int32_t* map_wth);

}  // namespace lfric::physics
