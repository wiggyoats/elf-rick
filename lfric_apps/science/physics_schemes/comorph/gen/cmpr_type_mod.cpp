// cmpr_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// cmpr_alloc (cmpr_type_mod.f90 lines 44-63)
void cmpr_alloc(cmpr_type& cmpr, int n_points) {
  cmpr.index_i = A1<int>(1, n_points);
  cmpr.index_j = A1<int>(1, n_points);
  return;
}

// cmpr_copy (cmpr_type_mod.f90 lines 83-98)
void cmpr_copy(cmpr_type& cmpr_in, cmpr_type& cmpr_out) {
  [[maybe_unused]] int ic = uninit_value<int>();
  cmpr_out.n_points = cmpr_in.n_points;
  if ((cmpr_out.n_points > 0)) {
    { const int _e1 = cmpr_out.n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      cmpr_out.index_i(ic) = cmpr_in.index_i(ic);
      cmpr_out.index_j(ic) = cmpr_in.index_j(ic);
    } }
  }
  return;
}

// cmpr_merge (cmpr_type_mod.f90 lines 104-231)
void cmpr_merge(cmpr_type& cmpr_a, cmpr_type& cmpr_b, cmpr_type& cmpr_m, int* index_ic_a_p, int* index_ic_b_p) {
  using comorph_constants_mod::nx_full;
  V1<int> index_ic_a{index_ic_a_p, 1};
  V1<int> index_ic_b{index_ic_b_p, 1};
  [[maybe_unused]] lg l_continue = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i_a = uninit_value<int>();
  [[maybe_unused]] int i_b = uninit_value<int>();
  [[maybe_unused]] int i_m = uninit_value<int>();
  [[maybe_unused]] int n_a = uninit_value<int>();
  [[maybe_unused]] int n_b = uninit_value<int>();
  if (((cmpr_a.n_points == 0) && (cmpr_b.n_points == 0))) {
    cmpr_m.n_points = 0;
  } else {
    if ((cmpr_a.n_points == 0)) {
      cmpr_copy(cmpr_b, cmpr_m);
    } else if ((cmpr_b.n_points == 0)) {
      cmpr_copy(cmpr_a, cmpr_m);
    } else {
      i_a = 1;
      i_b = 1;
      i_m = 1;
      l_continue = true;
      { while (l_continue) {
        n_a = ((((cmpr_a.index_j(i_a) - 1)) * nx_full) + cmpr_a.index_i(i_a));
        n_b = ((((cmpr_b.index_j(i_b) - 1)) * nx_full) + cmpr_b.index_i(i_b));
        if ((n_a < n_b)) {
          cmpr_m.index_i(i_m) = cmpr_a.index_i(i_a);
          cmpr_m.index_j(i_m) = cmpr_a.index_j(i_a);
          index_ic_a(i_a) = i_m;
          i_a = (i_a + 1);
        } else if ((n_b < n_a)) {
          cmpr_m.index_i(i_m) = cmpr_b.index_i(i_b);
          cmpr_m.index_j(i_m) = cmpr_b.index_j(i_b);
          index_ic_b(i_b) = i_m;
          i_b = (i_b + 1);
        } else {
          cmpr_m.index_i(i_m) = cmpr_a.index_i(i_a);
          cmpr_m.index_j(i_m) = cmpr_a.index_j(i_a);
          index_ic_a(i_a) = i_m;
          index_ic_b(i_b) = i_m;
          i_a = (i_a + 1);
          i_b = (i_b + 1);
        }
        i_m = (i_m + 1);
        if ((i_a > cmpr_a.n_points)) {
          l_continue = false;
          if ((i_b <= cmpr_b.n_points)) {
            { const int _e1 = cmpr_b.n_points;
            for (i = i_b; i <= _e1; ++i) {
              cmpr_m.index_i(i_m) = cmpr_b.index_i(i);
              cmpr_m.index_j(i_m) = cmpr_b.index_j(i);
              index_ic_b(i) = i_m;
              i_m = (i_m + 1);
            } }
          }
        } else if ((i_b > cmpr_b.n_points)) {
          l_continue = false;
          if ((i_a <= cmpr_a.n_points)) {
            { const int _e2 = cmpr_a.n_points;
            for (i = i_a; i <= _e2; ++i) {
              cmpr_m.index_i(i_m) = cmpr_a.index_i(i);
              cmpr_m.index_j(i_m) = cmpr_a.index_j(i);
              index_ic_a(i) = i_m;
              i_m = (i_m + 1);
            } }
          }
        }
      } }
      cmpr_m.n_points = (i_m - 1);
    }
  }
  return;
}

// cmpr_dealloc (cmpr_type_mod.f90 lines 69-77)
void cmpr_dealloc(cmpr_type& cmpr) {
  cmpr.index_j = decltype(cmpr.index_j)();
  cmpr.index_i = decltype(cmpr.index_i)();
  return;
}

}  // namespace lfric::physics::cm
