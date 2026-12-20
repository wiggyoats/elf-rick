// force_cloudfrac_consistency (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/force_cloudfrac_consistency.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// force_cloudfrac_consistency (force_cloudfrac_consistency.f90 lines 42-76)
void force_cloudfrac_consistency(int n_points, int n_points_super, float* cloudfracs_p) {
  using cloudfracs_type_mod::i_frac_liq;
  using cloudfracs_type_mod::i_frac_ice;
  using cloudfracs_type_mod::i_frac_bulk;
  V2<float> cloudfracs{cloudfracs_p, 1, (n_points_super), i_frac_liq, (i_frac_bulk) - (i_frac_liq) + 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    cloudfracs(ic, i_frac_bulk) = fmax2(fmin2(cloudfracs(ic, i_frac_bulk), (cloudfracs(ic, i_frac_liq) + cloudfracs(ic, i_frac_ice))), fmax2(cloudfracs(ic, i_frac_liq), cloudfracs(ic, i_frac_ice)));
  } }
  return;
}

}  // namespace lfric::physics::cm
