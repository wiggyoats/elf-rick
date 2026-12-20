#pragma once
#include <cstdint>

namespace lfric::physics {

// initial_cloud_kernel_mod: initial_cloud_code (arguments as the Fortran).
void initial_cloud_code(int32_t nlayers, double* rh_crit_wth, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth);

}  // namespace lfric::physics
