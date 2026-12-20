// pc2_checks (UM large_scale_cloud/pc2_checks.f90): PC2 cloud consistency checks.
#pragma once

namespace lfric::physics {

// Single column (row_length = rows = 1); all arrays are 1-D over model_levels
// (Fortran element k is array[k-1]). qcf2 is only used if l_mcr_qcf2.
void pc2_checks(const double* p_theta_levels, const double* p_rho_levels, double* t, double* cf, double* cfl,
                double* cff, double* q, double* qcl, double* qcf, bool l_mixing_ratio, int row_length, int rows,
                int model_levels, double* qcf2);

}  // namespace lfric::physics
