// interp_bl_kernel_mod (lfric_atm).
#pragma once
#include <cstdint>

namespace lfric::physics {

void interp_bl_code(int32_t nlayers, const double* rhokm_bl, const double* surf_interp, const double* ngstress_bl,
                    const double* wetrho_in_w3, double* rhokm_w2, double* surf_interp_w2, double* ngstress_w2,
                    double* wetrho_in_w2, const double* w2_rmultiplicity, int32_t ndf_wth, int32_t undf_wth,
                    const int32_t* map_wth, int32_t ndf_surf, int32_t undf_surf, const int32_t* map_surf,
                    int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3, int32_t ndf_w2, int32_t undf_w2,
                    const int32_t* map_w2, int32_t ndf_w2_2d, int32_t undf_w2_2d, const int32_t* map_w2_2d);

}  // namespace lfric::physics
