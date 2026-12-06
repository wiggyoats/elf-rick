// layersnow (JULES jules/science/snow/layersnow_mod.f90).
#include "physics/jules/layersnow_jls.hpp"

#include "physics/jules/modules/jules_snow_mod.hpp"

namespace lfric::physics {

void layersnow(int land_pts, int surft_pts, V1<int> surft_index, V1<double> snowdepth, V1<int> nsnow, V2<double> ds) {
  using jules_snow_mod::dzsnow;
  using jules_snow_mod::nsmax;

  for (int l = 1; l <= land_pts; ++l) nsnow(l) = 0;

  if (nsmax > 0) {
    for (int n = 1; n <= nsmax; ++n)
      for (int l = 1; l <= land_pts; ++l) ds(l, n) = 0.0;

    for (int k = 1; k <= surft_pts; ++k) {
      const int l = surft_index(k);
      if (snowdepth(l) >= dzsnow[0]) {
        double remains = snowdepth(l);
        int n;
        for (n = 1; n <= nsmax; ++n) {
          ds(l, n) = dzsnow[n - 1];
          remains = remains - dzsnow[n - 1];
          if (remains <= dzsnow[n - 1] || n == nsmax) {
            ds(l, n) = ds(l, n) + remains;
            break;
          }
        }
        nsnow(l) = n;
      }
    }
  }
}

}  // namespace lfric::physics
