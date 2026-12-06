// calc_baseflow_jules (JULES jules/science/soil/calc_baseflow_jules_mod.f90).
#include "physics/jules/calc_baseflow_jules_jls.hpp"

#include <cmath>
#include <limits>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"
#include "physics/jules/modules/jules_soil_mod.hpp"

namespace lfric::physics {

void calc_baseflow_jules(int npnts, int nshyd, int soil_pts, V1<int> soil_index, V2<double> b, V1<double> fexp,
                         V2<double> sthf, V1<double> ti_mean, V1<double> zdepth, V1<double> zw, V2<double> ksz,
                         V1<double> qbase, V2<double> qbase_l, V1<double> top_crit) {
  const double ti_max = jules_hydrology_mod::ti_max;
  const double zw_max = jules_hydrology_mod::zw_max;
  const bool l_baseflow_corr = jules_hydrology_mod::l_baseflow_corr;
  const bool l_vg_soil = jules_soil_mod::l_vg_soil;
  const double eps = std::numeric_limits<double>::epsilon();

  A2<double> bracket(1, npnts, 1, nshyd + 1), ksfz(1, npnts, 1, nshyd + 1), qbase_max_l(1, npnts, 1, nshyd + 1);
  A1<double> qbase_max(1, npnts), qbase_min(1, npnts);

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index(j);

    top_crit(i) = ti_max;
    qbase(i) = 0.0;
    qbase_max(i) = 0.0;
    for (int n = 1; n <= nshyd + 1; ++n) {
      qbase_l(i, n) = 0.0;
    }

    // Saturated hydraulic conductivity at the (frozen-reduced) layers and the deep layer
    if (l_vg_soil && l_baseflow_corr) {
      for (int n = 1; n <= nshyd; ++n) {
        if (sthf(i, n) < 1.0) {
          bracket(i, n) = frpow(1.0 - frpow(1.0 - sthf(i, n), b(i, n) + 1.0), 1.0 / (b(i, n) + 1.0));
          ksfz(i, n) = 0.5 * (ksz(i, n - 1) + ksz(i, n)) * frpow(1.0 - sthf(i, n), 0.5) * (1.0 - bracket(i, n)) *
                       (1.0 - bracket(i, n)) * std::exp(-ti_mean(i));
        } else {
          ksfz(i, n) = 0.0;
        }
      }

      if (sthf(i, nshyd) < 1.0) {
        ksfz(i, nshyd + 1) = (ksz(i, nshyd) / fexp(i)) * frpow(1.0 - sthf(i, nshyd), 0.5) *
                             (1.0 - bracket(i, nshyd)) * (1.0 - bracket(i, nshyd)) * std::exp(-ti_mean(i));
      } else {
        ksfz(i, nshyd + 1) = 0.0;
      }
    } else {
      for (int n = 1; n <= nshyd; ++n) {
        if (sthf(i, n) < 1.0) {
          ksfz(i, n) = 0.5 * (ksz(i, n - 1) + ksz(i, n)) * frpow(1.0 - sthf(i, n), 2.0 * b(i, n) + 3.0) *
                       std::exp(-ti_mean(i));
        } else {
          ksfz(i, n) = 0.0;
        }
      }
      if (sthf(i, nshyd) < 1.0) {
        ksfz(i, nshyd + 1) = ksz(i, nshyd) / fexp(i) * frpow(1.0 - sthf(i, nshyd), 2.0 * b(i, nshyd) + 3.0) *
                             std::exp(-ti_mean(i));
      } else {
        ksfz(i, nshyd + 1) = 0.0;
      }
    }  // l_vg_soil

    // (the "maximum water table depth is too small" warning, jules_print only, is omitted)

    // Flow out of the bottom of the soil column at zw_max
    qbase_min(i) = ksfz(i, nshyd + 1) * std::exp(-fexp(i) * (zw_max - zdepth(nshyd)));

    // Base flow from each soil layer
    for (int n = 1; n <= nshyd; ++n) {
      qbase_max_l(i, n) = ksfz(i, n) * (zdepth(n) - zdepth(n - 1));

      if (zw(i) <= zdepth(n - 1)) qbase_l(i, n) = qbase_max_l(i, n);

      if (zw(i) < zdepth(n) && zw(i) > zdepth(n - 1)) {
        qbase_l(i, n) = ksfz(i, n) * (zdepth(n) - zw(i));
      }

      if (n == 1 && zw(i) < zdepth(n)) {
        qbase_l(i, n) = ksfz(i, n) * (zdepth(n) - zw(i));
      }
    }

    // Base flow from the deep layer
    qbase_max_l(i, nshyd + 1) = ksfz(i, nshyd + 1) - qbase_min(i);
    if (zw(i) <= zdepth(nshyd)) {
      qbase_l(i, nshyd + 1) = qbase_max_l(i, nshyd + 1);
    } else {
      qbase_l(i, nshyd + 1) = ksfz(i, nshyd + 1) * std::exp(-fexp(i) * (zw(i) - zdepth(nshyd))) - qbase_min(i);
    }

    for (int n = 1; n <= nshyd + 1; ++n) {
      qbase_l(i, n) = fmax2(0.0, qbase_l(i, n));
      qbase(i) = qbase(i) + qbase_l(i, n);
      qbase_max(i) = qbase_max(i) + qbase_max_l(i, n);
    }

    if (qbase(i) > qbase_max(i)) qbase(i) = qbase_max(i);

    if (qbase_max(i) > eps && qbase(i) > qbase_max(i) * eps) {
      top_crit(i) = std::log(qbase_max(i) / qbase(i));
    }
  }
}

}  // namespace lfric::physics
