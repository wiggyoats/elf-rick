// mphys_air_density (UM large_scale_precipitation/mphys_air_density_mod.f90).
// Ported: l_mphys_nonshallow, not l_vol_interp_rho (the LFRic settings).
#include "science/physics_schemes/um/mphys_air_density_mod.hpp"

#include <stdexcept>

namespace lfric::physics {

// mphys_air_density
void mphys_air_density(int ni, int nz, const double* r_theta_levels, const double* r_rho_levels,
                       const double* rho_dry, const double* rho_r2, double* rhodz_dry, double* rhodz_moist,
                       double* deltaz) {
  // (i,1,k): i + ni * (k - 1); r_theta_levels has k from 0
  auto T = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(ni) * k; };
  auto K = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(ni) * (k - 1); };

  int k = 1;
  for (int i = 1; i <= ni; ++i) deltaz[K(i, k)] = r_rho_levels[K(i, k + 1)] - r_theta_levels[T(i, 0)];
  for (k = 2; k <= nz - 1; ++k)
    for (int i = 1; i <= ni; ++i) deltaz[K(i, k)] = r_rho_levels[K(i, k + 1)] - r_rho_levels[K(i, k)];
  k = nz;
  for (int i = 1; i <= ni; ++i) deltaz[K(i, k)] = r_theta_levels[T(i, k)] - r_rho_levels[K(i, k)];

  for (k = 1; k <= nz - 1; ++k) {
    for (int i = 1; i <= ni; ++i) {
      double interp = (r_theta_levels[T(i, k)] - r_rho_levels[K(i, k)]) /
                      (r_rho_levels[K(i, k + 1)] - r_rho_levels[K(i, k)]);
      double rho_th = (1.0 - interp) * rho_dry[K(i, k)] + interp * rho_dry[K(i, k + 1)];
      rhodz_dry[K(i, k)] = rho_th * deltaz[K(i, k)];
      rho_th = (1.0 - interp) * rho_r2[K(i, k)] / (r_rho_levels[K(i, k)] * r_rho_levels[K(i, k)]) +
               interp * rho_r2[K(i, k + 1)] / (r_rho_levels[K(i, k + 1)] * r_rho_levels[K(i, k + 1)]);
      rhodz_moist[K(i, k)] = rho_th * deltaz[K(i, k)];
    }
  }
  k = nz;
  for (int i = 1; i <= ni; ++i) {
    rhodz_dry[K(i, k)] = rho_dry[K(i, k)] * deltaz[K(i, k)];
    rhodz_moist[K(i, k)] =
        (rho_r2[K(i, k)] / (r_rho_levels[K(i, k)] * r_rho_levels[K(i, k)])) * deltaz[K(i, k)];
  }
  for (k = 1; k <= nz; ++k) {
    for (int i = 1; i <= ni; ++i) {
      double r_sq_factor = (r_theta_levels[T(i, k)] * r_theta_levels[T(i, k)]) /
                           (r_theta_levels[T(i, 0)] * r_theta_levels[T(i, 0)]);
      rhodz_dry[K(i, k)] = rhodz_dry[K(i, k)] * r_sq_factor;
      rhodz_moist[K(i, k)] = rhodz_moist[K(i, k)] * r_sq_factor;
    }
  }
}

}  // namespace lfric::physics
