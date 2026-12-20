// sea_rough_int (JULES jules/science/surface/sea_rough_int.f90).
#include "physics/jules/sea_rough_int.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void sea_rough_int(int points, int surft_pts, V1<int> surft_index, V1<int> /*pts_index*/, double /*charnock*/,
                   V2<double> /*charnock_w*/, V1<double> v_s, V1<double> /*recip_l_mo*/, V1<double> z0m,
                   V1<double> z0h) {
  using namespace jules_sea_seaice_mod;
  using planet_constants_mod::g;
  using planet_constants_mod::vkman;
  constexpr double visc_air = 1.4e-5;
  (void)points;
  double z0msea_max = 0.0, z0msea_hw = 0.0;

  switch (i_high_wind_drag) {
    case ip_hwdrag_limited:
      z0msea_max = z_10m / (std::exp(vkman / std::sqrt(cdn_max_sea)) - 1.0);
      break;
    case ip_hwdrag_reduced_v1:
      z0msea_max = z_10m / (std::exp(vkman / std::sqrt(cdn_max_sea)) - 1.0);
      z0msea_hw = z_10m / (std::exp(vkman / std::sqrt(cdn_hw_sea)) - 1.0);
      break;
    default:
      break;
  }

  if (iseasurfalg != ip_ss_coare_mq) throw std::runtime_error("sea_rough_int: iseasurfalg other than coare not ported");
  if (!l_10m_neut) throw std::runtime_error("sea_rough_int: .not. l_10m_neut not ported");

  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const double m10 = (v_s(l) / vkman) * std::log(1.0 + z_10m / z0m(l));
    const double charnock_int = b_chrn_coare + a_chrn_coare * fmax2(fmin2(m10, u10_max_coare), u10_min_coare);
    z0m(l) = charnock_int * fipow(v_s(l), 2) / g + 0.11 * visc_air / v_s(l);
    z0m(l) = fmax2(z0m(l), 7.0e-8);
    switch (i_high_wind_drag) {
      case ip_hwdrag_limited:
        z0m(l) = fmin2(z0m(l), z0msea_max);
        break;
      case ip_hwdrag_reduced_v1:
        if (m10 <= u_cdn_max) {
          z0m(l) = fmin2(z0m(l), z0msea_max);
        } else if (m10 >= u_cdn_hw) {
          z0m(l) = z0msea_hw;
        } else {
          const double cdn_lim_loc = cdn_max_sea + (cdn_hw_sea - cdn_max_sea) * (m10 - u_cdn_max) / (u_cdn_hw - u_cdn_max);
          z0m(l) = z_10m / (std::exp(vkman / std::sqrt(cdn_lim_loc)) - 1.0);
        }
        break;
      default:
        z0m(l) = fmin2(z0m(l), 0.015);
        break;
    }
    const double re_rough = v_s(l) * z0m(l) / visc_air;
    z0h(l) = fmin2(1.15e-4, 5.5e-5 / frpow(re_rough, 0.6));
  }
}

}  // namespace lfric::physics
