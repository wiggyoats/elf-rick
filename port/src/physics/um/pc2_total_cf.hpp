// pc2_total_cf_mod (UM): total cloud fraction update from liquid and ice changes.
#pragma once

namespace lfric::physics {

// pc2_total_cf
void pc2_total_cf(int points, const double* cfl, const double* cff, const double* deltacl, const double* deltacf,
                  double* cf);

}  // namespace lfric::physics
