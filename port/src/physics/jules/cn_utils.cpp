// get_can_ave_fac and nleaf_from_lai (JULES jules/control/shared/CN_utils_mod.f90).
#include "physics/jules/cn_utils.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void get_can_ave_fac(int ft, int land_pts, int veg_pts, V1<int> veg_index, V1<double> lai,
                     V1<double> can_averaging_fac) {
  using namespace jules_vegetation_mod;
  if (l_leaf_n_resp_fix) throw std::runtime_error("get_can_ave_fac: l_leaf_n_resp_fix not ported");
  constexpr double eps = std::numeric_limits<double>::epsilon();  // EPSILON(0.0)
  const double knl = pftparm::knl[ft - 1];

  for (int l = 1; l <= land_pts; ++l) can_averaging_fac(l) = 1.0;
  if (can_rad_mod == 6 && knl > eps) {
    for (int m = 1; m <= veg_pts; ++m) {
      const int l = veg_index(m);
      const double x_tmp = knl * lai(l);
      if (x_tmp > eps) {
        can_averaging_fac(l) = (1.0 - std::exp(-x_tmp)) / x_tmp;
      }
    }
  } else {
    for (int l = 1; l <= land_pts; ++l) can_averaging_fac(l) = 1.0;
  }
}

double nleaf_from_lai(int ft, double lai, double can_averaging_fac) {
  using namespace jules_vegetation_mod;
  if (l_trait_phys) throw std::runtime_error("nleaf_from_lai: l_trait_phys not ported");
  if (l_crop) throw std::runtime_error("nleaf_from_lai: l_crop not ported");
  return pftparm::nl0[ft - 1] * can_averaging_fac * pftparm::sigl[ft - 1] * lai;
}

}  // namespace lfric::physics
