// init_zero (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/init_zero.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// init_zero_2d (init_zero.f90 lines 34-57)
void init_zero_2d(int* lb_p, int* ub_p, double* field_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  V1<int> lb{lb_p, 1};
  V1<int> ub{ub_p, 1};
  V2<double> field{field_p, lb(1), (ub(1)) - (lb(1)) + 1, lb(2), (ub(2)) - (lb(2)) + 1};
  const double zero = 0.0;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  { const int _e1 = ny_full;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = nx_full;
    for (i = 1; i <= _e2; ++i) {
      field(i, j) = zero;
    } }
  } }
  return;
}

// init_zero_3d (init_zero.f90 lines 61-91)
void init_zero_3d(int* lb_p, int* ub_p, double* field_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  V1<int> lb{lb_p, 1};
  V1<int> ub{ub_p, 1};
  V3<double> field{field_p, lb(1), (ub(1)) - (lb(1)) + 1, lb(2), (ub(2)) - (lb(2)) + 1, lb(3), (ub(3)) - (lb(3)) + 1};
  const double zero = 0.0;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    { const int _e2 = ny_full;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = nx_full;
      for (i = 1; i <= _e3; ++i) {
        field(i, j, k) = zero;
      } }
    } }
  } }
  return;
}

// init_zero_cmpr (init_zero.f90 lines 95-119)
void init_zero_cmpr(cmpr_type& cmpr, int* lb_p, int* ub_p, double* field_p) {
  V1<int> lb{lb_p, 1};
  V1<int> ub{ub_p, 1};
  V2<double> field{field_p, lb(1), (ub(1)) - (lb(1)) + 1, lb(2), (ub(2)) - (lb(2)) + 1};
  const double zero = 0.0;
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    field(cmpr.index_i(ic), cmpr.index_j(ic)) = zero;
  } }
  return;
}

}  // namespace lfric::physics::cm
