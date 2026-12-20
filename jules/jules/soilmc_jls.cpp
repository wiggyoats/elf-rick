// soilmc (JULES jules/science/soil/soilmc_jls_mod.f90).
#include "jules/soilmc_jls.hpp"

#include "jules/modules/jules_soil_mod.hpp"
#include "jules/host/water_constants_mod.hpp"

namespace lfric::physics {

void soilmc(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V1<double> dz, V2<double> sthu,
            V2<double> v_sat, V2<double> v_wilt, V1<double> smc) {
  using jules_host::water_constants_mod::rho_water;
  const double zsmc = jules_soil_mod::zsmc;
  double z1, z2;

  for (int i = 1; i <= npnts; ++i) {
    smc(i) = 0.0;
  }

  z2 = 0.0;
  for (int n = 1; n <= nshyd; ++n) {
    z1 = z2;
    z2 = z2 + dz(n);
    if (z2 < zsmc) {
      for (int j = 1; j <= soil_pts; ++j) {
        const int i = soil_index(j);
        smc(i) = smc(i) + rho_water * dz(n) * (sthu(i, n) * v_sat(i, n) - v_wilt(i, n));
      }
    } else if (z2 >= zsmc && z1 < zsmc) {
      for (int j = 1; j <= soil_pts; ++j) {
        const int i = soil_index(j);
        smc(i) = smc(i) + rho_water * (zsmc - z1) * (sthu(i, n) * v_sat(i, n) - v_wilt(i, n));
      }
    }
  }
}

}  // namespace lfric::physics
