// phi_m_h_vol (JULES jules/science/surface/phi_m_h_vol.f90).
#include "physics/jules/phi_m_h_vol.hpp"

#include <cmath>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"

namespace lfric::physics {

void phi_m_h_vol(int /*points*/, int surft_pts, V1<int> surft_index, V1<int> pts_index, V1<double> recip_l_mo,
                 V2<double> z_uv, V2<double> z_tq, V1<double> z0m, V1<double> z0h, V1<double> phi_m,
                 V1<double> phi_h) {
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
      phi_m(l) = (1.0 + z0m(l) / z_uv(i, j)) * phi_m(l);
      phi_h(l) = (1.0 + z0h(l) / z_tq(i, j)) * phi_h(l);
      if (recip_l_mo(l) > 1.0e-06) {
        double phi_tmp_0 = zeta_0m + 0.5 * a * fipow(zeta_0m, 2) +
                           (b / d) * std::exp(-d * zeta_0m) * (d * fipow(zeta_0m, 2) + (1.0 - c) * (zeta_0m + 1.0 / d));
        double phi_tmp_1 = zeta_uv + 0.5 * a * fipow(zeta_uv, 2) +
                           (b / d) * std::exp(-d * zeta_uv) * (d * fipow(zeta_uv, 2) + (1.0 - c) * (zeta_uv + 1.0 / d));
        phi_m(l) = phi_m(l) - (phi_tmp_1 - phi_tmp_0) / (zeta_uv - zeta_0m);
        phi_tmp_0 = zeta_0h - (0.6 / a) * (1.0 - a * zeta_0h) * fipow(std::sqrt(1.0 + (2.0 / 3.0) * a * zeta_0h), 3) +
                    (b / d) * std::exp(-d * zeta_0h) * (d * fipow(zeta_0h, 2) + (1.0 - c) * (zeta_0h + 1.0 / d));
        phi_tmp_1 = zeta_tq - (0.6 / a) * (1.0 - a * zeta_tq) * fipow(std::sqrt(1.0 + (2.0 / 3.0) * a * zeta_tq), 3) +
                    (b / d) * std::exp(-d * zeta_tq) * (d * fipow(zeta_tq, 2) + (1.0 - c) * (zeta_tq + 1.0 / d));
        phi_h(l) = phi_h(l) - (phi_tmp_1 - phi_tmp_0) / (zeta_tq - zeta_0h);
      } else {
        phi_m(l) = phi_m(l) - 1.0;
        phi_h(l) = phi_h(l) - 1.0;
      }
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
      phi_m(l) = (1.0 + z0m(l) / z_uv(i, j)) * phi_m(l);
      phi_h(l) = (1.0 + z0h(l) / z_tq(i, j)) * phi_h(l);
      if (recip_l_mo(l) < -1.0e-06) {
        phi_m(l) = phi_m(l) + (1.0 / 12.0) * (fipow(x_uv, 3) - fipow(x_0m, 3)) / (zeta_uv - zeta_0m);
        phi_h(l) = phi_h(l) + 0.125 * (y_tq - y_0h) / (zeta_tq - zeta_0h);
      } else {
        phi_m(l) = phi_m(l) - 1.0;
        phi_h(l) = phi_h(l) - 1.0;
      }
    }
  }
}

}  // namespace lfric::physics
