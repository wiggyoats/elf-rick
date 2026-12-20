#pragma once
#include <cstdint>

namespace lfric::physics {

// pc2_checks_kernel_mod: pc2_checks_code (arguments as the Fortran).
void pc2_checks_code(int32_t nlayers, const double* mv_wth, const double* ml_wth, const double* mi_wth,
                     const double* ms_wth, const double* cfl_wth, const double* cff_wth, const double* bcf_wth,
                     const double* theta_wth, const double* exner_wth, const double* exner_w3,
                     double* dtheta_response_wth, double* dmv_response_wth, double* dmcl_response_wth,
                     double* dmci_response_wth, double* dms_response_wth, double* dcfl_response_wth,
                     double* dcff_response_wth, double* dbcf_response_wth, int32_t ndf_wth, int32_t undf_wth,
                     const int32_t* map_wth, int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3);

}  // namespace lfric::physics
