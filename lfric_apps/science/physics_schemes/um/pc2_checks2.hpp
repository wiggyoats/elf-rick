// pc2_checks2 (UM large_scale_cloud/pc2_checks2.f90): second PC2 consistency check (resets of liquid cloud).
#pragma once

namespace lfric::physics {

// Arrays (i,1,k) with i fastest: element (i,k) at [(i-1) + row_length*(k-1)].
// rhcrit is (rhc_row_length, rhc_rows, k) with rhc_row_length * rhc_rows = row_length or 1.
void pc2_checks2(const double* p_theta_levels, const double* rhcrit, int rhc_row_length, int rhc_rows, double* t,
                 double* cf, double* cfl, double* cff, double* q, double* qcl, bool l_mixing_ratio, int row_length,
                 int model_levels);

}  // namespace lfric::physics
