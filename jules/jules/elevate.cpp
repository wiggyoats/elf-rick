// elevate (JULES jules/science/surface/elevate.f90).
#include "jules/elevate.hpp"

#include <vector>

#include "support/fortran.hpp"
#include "jules/dewpnt_jls.hpp"
#include "jules/modules/theta_field_sizes_mod.hpp"
#include "jules/host/planet_constants_mod.hpp"
#include "jules/host/water_constants_mod.hpp"
#include "jules/host/qsat_mod.hpp"

namespace lfric::physics {

void elevate(int land_pts, int nsurft, V1<int> surft_pts, V1<int> land_index, V2<int> surft_index, V2<double> tl_1,
             V2<double> qw_1, V2<double> pstar, V2<double> surf_hgt, V1<bool> l_elev_absolute_height,
             V2<double> z_land, V2<double> t_elev, V2<double> q_elev) {
  using jules_host::planet_constants_mod::c_virtual;
  using jules_host::planet_constants_mod::cp;
  using jules_host::planet_constants_mod::g;
  using jules_host::planet_constants_mod::grcp;
  using jules_host::planet_constants_mod::r;
  using jules_host::planet_constants_mod::repsilon;
  using jules_host::water_constants_mod::lc;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;

  std::vector<double> tdew_store(std::size_t(t_i_length) * t_j_length);
  V2<double> tdew{tdew_store.data(), tl_1.lo1, tl_1.n1, tl_1.lo2};

  dewpnt(&qw_1(qw_1.lo1, qw_1.lo2), &pstar(pstar.lo1, pstar.lo2), &tl_1(tl_1.lo1, tl_1.lo2), t_i_length * t_j_length,
         tdew_store.data());

  for (int n = 1; n <= nsurft; ++n)
    for (int l = 1; l <= land_pts; ++l) {
      t_elev(l, n) = 0.0;
      q_elev(l, n) = 0.0;
    }

  for (int n = 1; n <= nsurft; ++n) {
    for (int k = 1; k <= surft_pts(n); ++k) {
      const int l = surft_index(k, n);
      const int j = (land_index(l) - 1) / t_i_length + 1;
      const int i = land_index(l) - (j - 1) * t_i_length;

      double delevation;
      if (l_elev_absolute_height(n)) {
        delevation = surf_hgt(l, n) - z_land(i, j);
      } else {
        delevation = surf_hgt(l, n);
      }

      t_elev(l, n) = tl_1(i, j) - delevation * grcp;

      if (t_elev(l, n) < tdew(i, j)) {
        const double tv = tdew(i, j) * (1.0 + c_virtual * qw_1(i, j));
        const double salr = g * (1.0 + lc * qw_1(i, j) / (r * tv * (1.0 - qw_1(i, j)))) /
                            (cp + frpow(lc, 2.0) * qw_1(i, j) * repsilon / (r * frpow(tv, 2.0) * (1.0 - qw_1(i, j))));
        const double z = (tl_1(i, j) - tdew(i, j)) / grcp;
        t_elev(l, n) = tdew(i, j) - (delevation - z) * salr;
        qsat(&q_elev(l, n), &t_elev(l, n), &pstar(i, j), 1);
      } else {
        q_elev(l, n) = qw_1(i, j);
      }
    }
  }
}

}  // namespace lfric::physics
