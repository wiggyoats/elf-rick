// ex_flux_uv (UM boundary_layer/ex_flux_uv.f90), ported for the lfric_atm BOMEX configuration.
#include "science/physics_schemes/um/ex_flux_uv.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "support/fortran.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"

namespace lfric::physics {

void ex_flux_uv(int n, int bl_levels, V2<double> u_v, V1<double> zhnl, V2<double> rdz_u_v, V2<double> rhokm_u_v,
                V2<double> f_ngstress_uv, V2<double> tau_xy_fd_uv, V2<double> tau_x_y, V2<double> tau_grad,
                V2<double> tau_non_grad) {
  using namespace bl_option_mod;
  std::vector<double> tau_surf_v(n);
  auto tau_surf = [&](int i) -> double& { return tau_surf_v[i - 1]; };

  if (ng_stress == BrownGrant97_limited || ng_stress == BrownGrant97_original) {
    for (int i = 1; i <= n; ++i) {
      const double sign_tau = fsign(one, tau_x_y(i, 1));
      double bl_stress_grad = std::fabs(tau_x_y(i, 1)) / zhnl(i);
      bl_stress_grad = fmin2(max_stress_grad, bl_stress_grad);
      tau_surf(i) = sign_tau * zhnl(i) * bl_stress_grad;
    }
  } else {
    for (int i = 1; i <= n; ++i) tau_surf(i) = tau_x_y(i, 1);
  }

  for (int k = 1; k <= bl_levels; ++k) {
    if (k > 1) {
      for (int i = 1; i <= n; ++i) {
        tau_grad(i, k) = rhokm_u_v(i, k) * (u_v(i, k) - u_v(i, k - 1)) * rdz_u_v(i, k);
        tau_non_grad(i, k) = f_ngstress_uv(i, k) * tau_surf(i);
        tau_x_y(i, k) = tau_grad(i, k) + tau_non_grad(i, k);
        if (jules_surface_mod::formdrag == jules_surface_mod::explicit_stress)
          tau_x_y(i, k) = tau_x_y(i, k) + tau_xy_fd_uv(i, k);
      }
    } else {
      for (int i = 1; i <= n; ++i) {
        tau_grad(i, k) = tau_x_y(i, 1);
        tau_non_grad(i, k) = zero;
      }
    }
  }
}

}  // namespace lfric::physics
