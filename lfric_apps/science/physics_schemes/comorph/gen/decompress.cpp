// decompress (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/decompress.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// decompress (decompress.f90 lines 39-82)
void decompress(cmpr_type& cmpr, float* field_cmpr_p, int* lb_p, int* ub_p, double* field_full_p) {
  V1<float> field_cmpr{field_cmpr_p, 1};
  V1<int> lb{lb_p, 1};
  V1<int> ub{ub_p, 1};
  V2<double> field_full{field_full_p, lb(1), (ub(1)) - (lb(1)) + 1, lb(2), (ub(2)) - (lb(2)) + 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    field_full(cmpr.index_i(ic), cmpr.index_j(ic)) = static_cast<double>(field_cmpr(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
