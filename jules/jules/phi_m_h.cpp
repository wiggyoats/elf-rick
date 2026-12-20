// phi_m_h (JULES jules/science/surface/phi_m_h.f90).
#include "physics/jules/phi_m_h.hpp"

#include <cmath>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

void phi_m_h(int /*points*/, int surft_pts, V1<int> surft_index, V1<int> pts_index, V1<double> recip_l_mo,
             V2<double> z_uv, V2<double> z_tq, V1<double> z0m, V1<double> z0h, V1<double> phi_m, V1<double> phi_h) {
  using namespace jules_surface_mod;
  const int t_i_length = theta_field_sizes::t_i_length;
  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = (pts_index(l) - 1) / t_i_length + 1;
    const int i = pts_index(l) - (j - 1) * t_i_length;
    const double phi_mn = std::log((z_uv(i, j) + z0m(l)) / z0m(l));
    const double phi_hn = std::log((z_tq(i, j) + z0m(l)) / z0h(l));
    const double zeta_uv = (z_uv(i, j) + z0m(l)) * recip_l_mo(l);
    const double zeta_tq = (z_tq(i, j) + z0m(l)) * recip_l_mo(l);
    const double zeta_0m = z0m(l) * recip_l_mo(l);
    const double zeta_0h = z0h(l) * recip_l_mo(l);
    if (recip_l_mo(l) >= 0.0) {
      phi_m(l) = phi_mn + a * (zeta_uv - zeta_0m) +
                 b * ((zeta_uv - c_over_d) * std::exp(-d * zeta_uv) - (zeta_0m - c_over_d) * std::exp(-d * zeta_0m));
      const double phi_h_fz1 = std::sqrt(1.0 + (2.0 / 3.0) * a * zeta_tq);
      const double phi_h_fz0 = std::sqrt(1.0 + (2.0 / 3.0) * a * zeta_0h);
      phi_h(l) = phi_hn + phi_h_fz1 * phi_h_fz1 * phi_h_fz1 - phi_h_fz0 * phi_h_fz0 * phi_h_fz0 +
                 b * ((zeta_tq - c_over_d) * std::exp(-d * zeta_tq) - (zeta_0h - c_over_d) * std::exp(-d * zeta_0h));
    } else {
      const double x_uv_sq = std::sqrt(1.0 - 16.0 * zeta_uv);
      const double x_0m_sq = std::sqrt(1.0 - 16.0 * zeta_0m);
      const double x_uv = std::sqrt(x_uv_sq);
      const double x_0m = std::sqrt(x_0m_sq);
      phi_m(l) = phi_mn - 2.0 * std::log((1.0 + x_uv) / (1.0 + x_0m)) -
                 std::log((1.0 + x_uv_sq) / (1.0 + x_0m_sq)) + 2.0 * (std::atan(x_uv) - std::atan(x_0m));
      const double y_tq = std::sqrt(1.0 - 16.0 * zeta_tq);
      const double y_0h = std::sqrt(1.0 - 16.0 * zeta_0h);
      phi_h(l) = phi_hn - 2.0 * std::log((1.0 + y_tq) / (1.0 + y_0h));
    }
  }
}

}  // namespace lfric::physics
