// bm_ez_diagnosis (UM large_scale_cloud/bm_ez_diagnosis.f90): entrainment-zone diagnosis for the bimodal cloud.
#pragma once

namespace lfric::physics {

// Arrays (i,1,k): element (i,k) at [(i-1) + row_length*(k-1)]; zh, zhsc, dzh, bl_type_7 are (i).
// kez_* are written for every level (initialised to 1).
void bm_ez_diagnosis(int row_length, const double* p_theta_levels, const double* tgrad_bm, const double* z_theta,
                     const double* ri_bm, const double* zh, const double* zhsc, const double* dzh,
                     const double* bl_type_7, int levels, const double* t, const double* q, bool l_mixing_ratio,
                     int* kez_inv, int* kez_bottom, int* kez_top);

}  // namespace lfric::physics
