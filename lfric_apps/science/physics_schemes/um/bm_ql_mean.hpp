// bm_ql_mean (UM large_scale_cloud/bm_ql_mean.f90): mean total water below each level.
#pragma once

namespace lfric::physics {

// Arrays (i,1,k): element (i,k) at [(i-1) + row_length*(k-1)].
void bm_ql_mean(int row_length, int nlevels, const double* qt_in, const double* p_theta_levels, double* ql_mean);

}  // namespace lfric::physics
