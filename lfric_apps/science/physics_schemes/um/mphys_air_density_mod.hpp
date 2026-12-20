// mphys_air_density (UM large_scale_precipitation/mphys_air_density_mod.f90).
#pragma once

namespace lfric::physics {

// mphys_air_density_mod: mphys_air_density. Arrays are the Fortran explicit-shape arrays, flat
// (ni columns, j = 1): r_theta_levels(ni,1,0:nz), the others (ni,1,nz).
void mphys_air_density(int ni, int nz, const double* r_theta_levels, const double* r_rho_levels,
                       const double* rho_dry, const double* rho_r2, double* rhodz_dry, double* rhodz_moist,
                       double* deltaz);

}  // namespace lfric::physics
