// bl_exp_du_kernel_mod (lfric_atm).
#pragma once
#include <cstdint>

namespace lfric::physics {

void bl_exp_du_code(int32_t nlayers, int32_t nfaces, double* tau, double* tau_land, double* tau_ssi,
                    const double* rhokm, const double* rdz, const double* u_physics, const double* surf_interp,
                    const double* ngstress, const double* fd_tau, const double* sea_current,
                    const int32_t* face_selector_ew, const int32_t* face_selector_ns, int32_t ndf_half,
                    int32_t undf_half, const int32_t* map_half, int32_t ndf_2d, int32_t undf_2d,
                    const int32_t* map_2d, int32_t ndf_full, int32_t undf_full, const int32_t* map_full,
                    int32_t ndf_rdz, int32_t undf_rdz, const int32_t* map_rdz, int32_t ndf_surf, int32_t undf_surf,
                    const int32_t* map_surf, int32_t ndf_curr, int32_t undf_curr, const int32_t* map_curr,
                    int32_t ndf_w3_2d, int32_t undf_w3_2d, const int32_t* map_w3_2d);

}  // namespace lfric::physics
