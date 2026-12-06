// spectral_gwd_kernel_mod: USSP spectral gravity-wave drag
#pragma once
#include <cstdint>

namespace lfric::physics {

// spectral_gwd_code (arguments as the Fortran). A tau_* pointer that is nullptr stands for the Fortran
// `associated(tau, empty_real_data)` (that diagnostic is off). ussp_heating is the &spectral_gwd item.
void spectral_gwd_code(int32_t nlayers, int32_t seg_len, double* du_spectral_gwd, double* dv_spectral_gwd,
                       double* dtemp_spectral_gwd, const double* u_in_w3, const double* v_in_w3,
                       const double* wetrho_in_w3, const double* exner_in_wth, const double* theta_in_wth,
                       const double* height_w3, const double* height_wth, const double* totalppn_2d,
                       const double* latitude, double* tau_east_spectral_gwd, double* tau_south_spectral_gwd,
                       double* tau_west_spectral_gwd, double* tau_north_spectral_gwd, int32_t ndf_w3,
                       int32_t undf_w3, const int32_t* map_w3, int32_t ndf_wth, int32_t undf_wth,
                       const int32_t* map_wth, int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d);

}  // namespace lfric::physics
