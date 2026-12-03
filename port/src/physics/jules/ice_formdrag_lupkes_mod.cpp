// ice_formdrag_lupkes (JULES jules/science/surface/ice_formdrag_lupkes_mod.f90).
#include "physics/jules/ice_formdrag_lupkes_mod.hpp"

#include <cmath>
#include <limits>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void ice_formdrag_lupkes(V2<double> flandg, V2<double> ice_fract, V2<double> z0m_ice, V2<double> z0m_sea,
                         V2<double> cd_int_stb, V2<double> cd_sea_stb, V2<double> z1_tq_sea,
                         V2<double> z1_tq_top_sea, V2<double> cd_frm) {
  using namespace jules_sea_seaice_mod;
  using planet_constants_mod::vkman;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  constexpr double epsilon0 = std::numeric_limits<double>::epsilon();

  const double a_star = 1.0 / (1.0 - frpow(d_floe_min / d_floe_max, 1.0 / beta_floe));
  for (int j = 1; j <= t_j_length; ++j) {
    for (int i = 1; i <= t_i_length; ++i) {
      if (flandg(i, j) < 1.0) {
        if (ice_fract(i, j) > std::sqrt(epsilon0)) {
          const double hf = h_freeboard_max * ice_fract(i, j) + h_freeboard_min * (1.0 - ice_fract(i, j));
          const double di = d_floe_min * frpow(a_star / (a_star - ice_fract(i, j)), beta_floe);
          const double dw = di * (1.0 / std::sqrt(ice_fract(i, j)) - 1.0);
          const double shlt = 1.0 - std::exp(-ss_floe * dw / hf);
          const double int_u2_sea = fipow(std::log(1.0 + hf / z0m_sea(i, j)) - 1.0, 2) + 1.0;
          const double int_u2_ice = fipow(std::log(1.0 + hf / z0m_ice(i, j)) - 1.0, 2) + 1.0;
          double cd_sea, cd_int;
          if (l_stability_lupkes) {
            cd_sea = cd_sea_stb(i, j);
            cd_int = cd_int_stb(i, j);
          } else if (jules_surface_mod::i_modiscopt == jules_surface_mod::on) {
            cd_sea = fipow(vkman / std::log(1.0 + z1_tq_top_sea(i, j) / z0m_sea(i, j)), 2);
            cd_int = fipow(vkman / std::log(1.0 + z1_tq_top_sea(i, j) / z0m_ice(i, j)), 2);
          } else {
            cd_sea = fipow(vkman / std::log(1.0 + z1_tq_sea(i, j) / z0m_sea(i, j)), 2);
            cd_int = fipow(vkman / std::log(1.0 + z1_tq_sea(i, j) / z0m_ice(i, j)), 2);
          }
          cd_frm(i, j) = (ce_floe / 2.0) * (1.0 / fipow(vkman, 2)) * (hf / di) * fipow(shlt, 2) *
                         ((1.0 - ice_fract(i, j)) * cd_sea * int_u2_sea + ice_fract(i, j) * cd_int * int_u2_ice);
        } else {
          cd_frm(i, j) = 0.0;
        }
      }
    }
  }
}

}  // namespace lfric::physics
