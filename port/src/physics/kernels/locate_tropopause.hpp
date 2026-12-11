#pragma once
#include <cstdint>

namespace lfric::physics {

// locate_tropopause_kernel_mod: locate_tropopause_code (arguments as the Fortran, one cell). The WMO lapse-rate
// tropopause between 500 and 50 hPa, else the cold point.
void locate_tropopause_code(int32_t nlayers, const double* theta, const double* exner_in_wth, const double* height_wth,
                            int32_t* trop_level, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                            int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d);

}  // namespace lfric::physics
