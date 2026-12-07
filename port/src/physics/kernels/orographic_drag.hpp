// orographic_drag_kernel_mod: UM orographic flow-blocking drag and gravity-wave drag
#pragma once
#include <cstdint>

namespace lfric::physics {

// orographic_drag_kernel_code (arguments as the Fortran; mr_cf is the captured mr_ci). A taux/tauy pointer that is
// nullptr stands for the Fortran `associated(tau, empty_real_data)` (that diagnostic is off).
void orographic_drag_code(int32_t max_pos_cells, int32_t nlayers, double* du_orog_blk, double* dv_orog_blk,
                          double* du_orog_gwd, double* dv_orog_gwd, double* dtemp_orog_blk, double* dtemp_orog_gwd,
                          const double* u_in_w3, const double* v_in_w3, const double* wetrho_in_w3,
                          const double* theta_in_wth, const double* exner_in_wth, const double* sd_orog,
                          const double* grad_xx_orog, const double* grad_xy_orog, const double* grad_yy_orog,
                          const double* mr_v, const double* mr_cl, const double* mr_cf, const double* height_w3,
                          const double* height_wth, double* taux_orog_blk, double* tauy_orog_blk,
                          double* taux_orog_gwd, double* tauy_orog_gwd, int32_t ndf_w3, int32_t undf_w3,
                          const int32_t* map_w3, int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth,
                          int32_t ndf_2d, int32_t undf_2d, const int32_t* map_2d, int32_t seg_len,
                          const int32_t* cell_index);

}  // namespace lfric::physics
