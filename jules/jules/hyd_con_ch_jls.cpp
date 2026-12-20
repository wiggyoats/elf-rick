// hyd_con_ch (hyd_con_ch_mod.f90) and hyd_con_ic (hyd_con_ic_mod.f90).
#include "physics/jules/hyd_con_ch_jls.hpp"

#include <limits>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"

namespace lfric::physics {

void hyd_con_ch(int npnts, int soil_pts, V1<int> soil_index, V1<double> b, V1<double> ks, V1<double> thetak,
                V1<double> k, V1<double> dk_dthk) {
  (void)npnts;
  const double small_value = std::numeric_limits<double>::epsilon();  // EPSILON(0.0)
  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);
    dk_dthk(i) = 0.0;
    if ((thetak(i) >= small_value) && (thetak(i) < 1.0)) {
      k(i) = ks(i) * frpow(thetak(i), 2.0 * b(i) + 3.0);
      dk_dthk(i) = (2.0 * b(i) + 3.0) * ks(i) * (frpow(thetak(i), 2.0 * b(i) + 2.0));
    } else if (thetak(i) < small_value) {
      k(i) = 0.0;
    } else {
      k(i) = ks(i);
    }
  }
}

void hyd_con_ic(int npnts, int soil_pts, V1<int> soil_index, V1<double> b, V1<double> ks, V1<double> thetak,
                V1<double> k, V1<double> dk_dthk) {
  if (jules_soil_mod::l_vg_soil) throw std::runtime_error("hyd_con_ic: l_vg_soil (hyd_con_vg) not ported");
  hyd_con_ch(npnts, soil_pts, soil_index, b, ks, thetak, k, dk_dthk);
}

}  // namespace lfric::physics
