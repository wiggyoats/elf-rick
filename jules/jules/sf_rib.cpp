// sf_rib (JULES jules/science/surface/sf_rib.f90).
#include "jules/sf_rib.hpp"

#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"

namespace lfric::physics {

void sf_rib(int /*points*/, int surft_pts, V1<int> pts_index, V1<int> surft_index, V2<double> bq_1, V2<double> bt_1,
            V1<double> qstar, V1<double> q_elev, V1<double> resft, V1<double> t_elev, V1<double> tstar,
            V2<double> vshr, V1<double> z0h, V1<double> z0m, V1<double> zdt, V2<double> z1_tq, V2<double> z1_uv,
            bool l_vegdrag, V1<double> rib, V1<double> db) {
  using jules_host::planet_constants_mod::cp;
  using jules_host::planet_constants_mod::g;
  const int t_i_length = theta_field_sizes::t_i_length;
  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = (pts_index(l) - 1) / t_i_length + 1;
    const int i = pts_index(l) - (j - 1) * t_i_length;
    double dtemp;
    if (l_vegdrag) {
      dtemp = t_elev(l) - tstar(l) + (g / cp) * (z1_tq(i, j) + zdt(l) - z0h(l));
    } else {
      dtemp = t_elev(l) - tstar(l) + (g / cp) * (z1_tq(i, j) + z0m(l) - z0h(l));
    }
    const double dq = q_elev(l) - qstar(l);
    db(l) = g * (bt_1(i, j) * dtemp + bq_1(i, j) * resft(l) * dq);
    rib(l) = z1_uv(i, j) * db(l) / (vshr(i, j) * vshr(i, j));
  }
}

}  // namespace lfric::physics
