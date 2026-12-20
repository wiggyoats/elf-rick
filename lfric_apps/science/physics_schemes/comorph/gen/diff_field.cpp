// diff_field (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/diff_field.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// diff_field_cmpr (diff_field.f90 lines 36-70)
void diff_field_cmpr(cmpr_type& cmpr, int* lb_in_p, int* ub_in_p, double* field_in_p, int* lb_out_p, int* ub_out_p, double* field_out_p) {
  V1<int> lb_in{lb_in_p, 1};
  V1<int> ub_in{ub_in_p, 1};
  V2<double> field_in{field_in_p, lb_in(1), (ub_in(1)) - (lb_in(1)) + 1, lb_in(2), (ub_in(2)) - (lb_in(2)) + 1};
  V1<int> lb_out{lb_out_p, 1};
  V1<int> ub_out{ub_out_p, 1};
  V2<double> field_out{field_out_p, lb_out(1), (ub_out(1)) - (lb_out(1)) + 1, lb_out(2), (ub_out(2)) - (lb_out(2)) + 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  { const int _e1 = cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i = cmpr.index_i(ic);
    j = cmpr.index_j(ic);
    field_out(i, j) = (field_in(i, j) - field_out(i, j));
  } }
  return;
}

}  // namespace lfric::physics::cm
