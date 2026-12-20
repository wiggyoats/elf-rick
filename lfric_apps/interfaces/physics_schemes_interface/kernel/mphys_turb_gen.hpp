#pragma once
#include <cstdint>

namespace lfric::physics {

// mphys_turb_gen_kernel_mod: mphys_turb_gen_code (arguments as the Fortran).
void mphys_turb_gen_code(int32_t nlayers, int32_t seg_len, const double* theta, const double* mr_v,
                         const double* mr_cl, const double* mr_ci, const double* mr_s, const double* ns_mphys,
                         const double* ni_mphys, const double* cfl, const double* cff, const double* bcf,
                         const double* exner, const double* rho, const double* wvar, const double* dz_in_wth,
                         double* dtheta, double* dmr_v, double* dmr_cl, double* dmr_ci, double* dmr_s,
                         double* dcfl, double* dcff, double* dbcf, int32_t ndf_wth, int32_t undf_wth,
                         const int32_t* map_wth);

}  // namespace lfric::physics
