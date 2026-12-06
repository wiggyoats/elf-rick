// soil_hyd_update (JULES jules/science/soil/soil_hyd_update_mod.f90).
#include "physics/jules/soil_hyd_update_jls.hpp"

#include "physics/jules/modules/jules_hydrology_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

void soil_hyd_update(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V1<double> dz, V2<double> v_sat,
                     V1<double> zdepth, V1<double> smclzw, V1<double> sthzw, V2<double> smclsat,
                     V1<double> smclsatzw) {
  (void)npnts;
  using water_constants_mod::rho_water;
  const double zw_max = jules_hydrology_mod::zw_max;

  for (int n = 1; n <= nshyd; ++n) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index(j);
      smclsat(i, n) = rho_water * dz(n) * v_sat(i, n);
    }
  }

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    smclsatzw(i) = rho_water * v_sat(i, nshyd) * (zw_max - zdepth(nshyd));
    smclzw(i) = sthzw(i) * smclsatzw(i);
  }
}

}  // namespace lfric::physics
