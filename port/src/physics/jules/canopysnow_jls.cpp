// canopysnow (JULES jules/science/snow/canopysnow_mod.f90).
#include "physics/jules/canopysnow_jls.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_science_fixes_mod.hpp"
#include "physics/jules/modules/jules_snow_mod.hpp"

namespace lfric::physics {

void canopysnow(int land_pts, int surft_pts, double timestep, bool cansnowtile, V1<int> surft_index,
                V1<double> catch_snow, V1<double> con_snow, V1<double> ls_snow, V1<double> ls_graup,
                V1<double> unload_backgrnd_surft, V1<double> melt_surft, V1<double> snow_can, V1<double> snowfall,
                V1<double> graupfall) {
  (void)land_pts;
  using jules_snow_mod::snowinterceptfact;
  using jules_snow_mod::snowunloadfact;
  namespace sf = jules_science_fixes_mod;

  if (cansnowtile) {
    A1<double> intercept(1, surft_pts), unload(1, surft_pts);
    for (int k = 1; k <= surft_pts; ++k) {
      const int i = surft_index(k);
      snowfall(i) = (ls_snow(i) - ls_graup(i) + con_snow(i)) * timestep;
      graupfall(i) = ls_graup(i) * timestep;
      intercept(k) = snowinterceptfact * (catch_snow(i) - snow_can(i)) * (1.0 - std::exp(-snowfall(i) / catch_snow(i)));
      unload(k) = snowunloadfact * melt_surft(i) * timestep + unload_backgrnd_surft(i) * snow_can(i) * timestep;
      const int opt = sf::i_fix_neg_snow;
      if (opt == sf::ip_fix_neg_snow_none || opt == sf::ip_fix_neg_snow_none_corr) {
        unload(k) = fmax2(fmin2(unload(k), snow_can(i)), 0.0);
        snow_can(i) = snow_can(i) + intercept(k) - unload(k);
      } else if (opt == sf::ip_fix_neg_snow_v1 || opt == sf::ip_fix_neg_snow_v2 || opt == sf::ip_fix_neg_snow_v3) {
        intercept(k) = fmax2(0.0, intercept(k));
        if (opt == sf::ip_fix_neg_snow_v1) {
          unload(k) = fmax2(0.0, unload(k));
        } else {
          unload(k) = fmax2(fmin2(unload(k), snow_can(i)), 0.0);
        }
        snow_can(i) = snow_can(i) + intercept(k) - unload(k);
        if (snow_can(i) > catch_snow(i)) {
          unload(k) = unload(k) + (snow_can(i) - catch_snow(i));
          snow_can(i) = catch_snow(i);
        }
      }
      snowfall(i) = snowfall(i) + graupfall(i) - intercept(k) + unload(k);
    }
  } else {
    for (int k = 1; k <= surft_pts; ++k) {
      const int i = surft_index(k);
      snowfall(i) = (ls_snow(i) + con_snow(i)) * timestep;
      graupfall(i) = ls_graup(i) * timestep;
    }
  }
}

}  // namespace lfric::physics
