// pc2_total_cf_mod (UM), bit for bit.
#include "science/physics_schemes/um/pc2_total_cf.hpp"

#include "support/fortran.hpp"

namespace lfric::physics {

// pc2_total_cf
void pc2_total_cf(int points, const double* cfl, const double* cff, const double* deltacl, const double* deltacf,
                  double* cf) {
  double deltac_1, deltac_2, cf_1, cf_2;
  for (int i = 0; i < points; ++i) {
    if (deltacl[i] > 0.0 && cfl[i] < 1.0) {
      deltac_1 = fmin2(deltacl[i], (1.0 - cf[i]));
      cf_1 = fmin2(cf[i] + deltacl[i], 1.0);
    } else if (deltacl[i] < 0.0 && cfl[i] > 0.0) {
      deltac_1 = fmax2(deltacl[i], (cff[i] - cf[i]));
      cf_1 = fmax2(cf[i] + deltacl[i], cff[i]);
    } else {
      deltac_1 = 0.0;
      cf_1 = cf[i];
    }

    if (deltacf[i] > 0.0 && cff[i] < 1.0) {
      deltac_2 = fmin2(deltacf[i], (1.0 - cf[i]));
      cf_2 = fmin2(cf[i] + deltacf[i], 1.0);
    } else if (deltacf[i] < 0.0 && cff[i] > 0.0) {
      deltac_2 = fmax2(deltacf[i], (cfl[i] - cf[i]));
      cf_2 = fmax2(cf[i] + deltacf[i], cfl[i]);
    } else {
      deltac_2 = 0.0;
      cf_2 = cf[i];
    }

    cf[i] = cf[i] + deltac_1 + deltac_2;
    if (deltac_1 == 0.0) cf[i] = cf_2;
    if (deltac_2 == 0.0) cf[i] = cf_1;
    cf[i] = fmax2(fmin2(cf[i], 1.0), 0.0);
  }
}

}  // namespace lfric::physics
