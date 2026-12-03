// stdev1 (JULES jules/science/surface/stdev1.f90).
#include "physics/jules/stdev1.hpp"

#include <cmath>

#include "physics/fortran.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void stdev1(int /*points*/, int surft_pts, V1<int> pts_index, V1<int> surft_index, V2<double> fld_sea, V2<double> bq_1,
            V2<double> bt_1, V1<double> fqw_1, V1<double> ftl_1, V1<double> rhokm_1, V2<double> rhostar,
            V2<double> vshr, V1<double> z0m, V2<double> z1_tq, V1<double> tile_frac, V2<double> q1_sd,
            V2<double> t1_sd) {
  using planet_constants_mod::g;
  const int t_i_length = theta_field_sizes::t_i_length;
  for (int k = 1; k <= surft_pts; ++k) {
    const int l = surft_index(k);
    const int j = (pts_index(l) - 1) / t_i_length + 1;
    const int i = pts_index(l) - (j - 1) * t_i_length;
    const double vs = std::sqrt(rhokm_1(l) / rhostar(i, j) * vshr(i, j));
    const double vsf1_cubed =
        1.25 * g * (z1_tq(i, j) + z0m(l)) * (bt_1(i, j) * ftl_1(l) + bq_1(i, j) * fqw_1(l)) / rhostar(i, j);
    if (vsf1_cubed > 0.0) {
      const double ws1 = frpow(vsf1_cubed + vs * vs * vs, 1.0 / 3.0);
      t1_sd(i, j) = t1_sd(i, j) + fmax2(0.0, fld_sea(i, j) * tile_frac(l) * 1.93 * ftl_1(l) / (rhostar(i, j) * ws1));
      q1_sd(i, j) = q1_sd(i, j) + fmax2(0.0, fld_sea(i, j) * tile_frac(l) * 1.93 * fqw_1(l) / (rhostar(i, j) * ws1));
    }
  }
}

}  // namespace lfric::physics
