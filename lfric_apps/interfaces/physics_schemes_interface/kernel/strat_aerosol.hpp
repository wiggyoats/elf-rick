#pragma once
#include <cstdint>

namespace lfric::physics {

// strat_aerosol_kernel_mod: strat_aerosol_code (arguments as the Fortran, one cell). Sulphuric acid aerosol:
// zero up to the tropopause, above it the mixing ratio of sulphuric_strat_column spread over the pressure there.
void strat_aerosol_code(int32_t nlayers, double* sulphuric, const int32_t* trop_level, const double* exner,
                        int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth, int32_t ndf_2d, int32_t undf_2d,
                        const int32_t* map_2d, int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3);

}  // namespace lfric::physics
