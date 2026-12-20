#pragma once
#include <cstdint>

namespace lfric::physics {

// fsd_condensate_kernel_mod: fsd_condensate_code (arguments as the Fortran).
void fsd_condensate_code(int32_t nlayers, double* sigma_mc_wth, double* f_arr_wth, const double* acf_wth,
                         const double* cff_wth, const double* cca_wth, const double* dz_wth, const double* delta,
                         int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth, int32_t ndf_farr,
                         int32_t undf_farr, const int32_t* map_farr);

}  // namespace lfric::physics
