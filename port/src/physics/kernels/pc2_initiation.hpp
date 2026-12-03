#pragma once
#include <cstdint>

namespace lfric::physics {

// pc2_initiation_kernel_mod: pc2_initiation_code (arguments as the Fortran). The Fortran's
// sskew_bm, svar_bm and svar_tb are pointers that may point at empty_real_data (not
// requested): pass nullptr for those.
void pc2_initiation_code(
    int32_t nlayers, int32_t seg_len, const double* mv_wth, const double* ml_wth, const double* mi_wth,
    const double* ms_wth, const double* cfl_wth, const double* cff_wth, const double* bcf_wth,
    const double* theta_wth, const double* exner_wth, const double* exner_w3, const double* dsldzm,
    const double* mix_len_bm, const double* wvar, const double* gradrinr, const double* zh, const double* zhsc,
    const double* inv_depth, const int32_t* bl_type_ind, const double* tau_dec_bm, const double* tau_hom_bm,
    const double* tau_mph_bm, const double* mv_n_wth, const double* ml_n_wth, const double* theta_n_wth,
    const double* exner_n_wth, const double* zlcl_mixed, const int32_t* cumulus, const double* height_wth,
    double* dtheta_inc_wth, double* dmv_inc_wth, double* dmcl_inc_wth, double* dmci_inc_wth, double* dms_inc_wth,
    double* dcfl_inc_wth, double* dcff_inc_wth, double* dbcf_inc_wth, double* sskew_bm, double* svar_bm,
    double* svar_tb, const double* rh_crit_wth, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
    int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3, int32_t ndf_2d, int32_t undf_2d,
    const int32_t* map_2d, int32_t ndf_bl, int32_t undf_bl, const int32_t* map_bl);

}  // namespace lfric::physics
