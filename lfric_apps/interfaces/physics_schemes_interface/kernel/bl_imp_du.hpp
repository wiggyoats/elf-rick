// bl_imp_du_kernel_mod (lfric_atm).
#pragma once
#include <cstdint>

namespace lfric::physics {

void bl_imp_du_code(int32_t nlayers, int32_t outer, double* du_bl, double* dissip, double* tau, double* wind10m,
                    double* wind10m_neut, const double* tau_land, double* tau_ssi, double* pseudotau,
                    const double* rhokm, const double* rdz, const double* dtrdz, const double* wetrho,
                    const double* u_physics, const double* u_phys_latest, const double* surf_interp,
                    const double* dw_bl, const double* dA, const double* height_w1, const double* height_w2,
                    const int32_t* face_selector_ew, const int32_t* face_selector_ns, int32_t ndf_w2,
                    int32_t undf_w2, const int32_t* map_w2, int32_t ndf_w2_2d, int32_t undf_w2_2d,
                    const int32_t* map_w2_2d, int32_t ndf_w1, int32_t undf_w1, const int32_t* map_w1,
                    int32_t ndf_w2_surf, int32_t undf_w2_surf, const int32_t* map_w2_surf, int32_t ndf_wth,
                    int32_t undf_wth, const int32_t* map_wth, int32_t ndf_w3_2d, int32_t undf_w3_2d,
                    const int32_t* map_w3_2d);

}  // namespace lfric::physics
