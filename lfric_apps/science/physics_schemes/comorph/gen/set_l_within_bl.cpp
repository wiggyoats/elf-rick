// set_l_within_bl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_l_within_bl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// set_l_within_bl (set_l_within_bl.f90 lines 34-83)
void set_l_within_bl(cmpr_type& cmpr, int k, int* lb_h_p, int* ub_h_p, double* height_half_p, int* lb_t_p, int* ub_t_p, double* z_bl_top_p, lg* l_within_bl_p) {
  V1<int> lb_h{lb_h_p, 1};
  V1<int> ub_h{ub_h_p, 1};
  V3<double> height_half{height_half_p, lb_h(1), (ub_h(1)) - (lb_h(1)) + 1, lb_h(2), (ub_h(2)) - (lb_h(2)) + 1, lb_h(3), (ub_h(3)) - (lb_h(3)) + 1};
  V1<int> lb_t{lb_t_p, 1};
  V1<int> ub_t{ub_t_p, 1};
  V2<double> z_bl_top{z_bl_top_p, lb_t(1), (ub_t(1)) - (lb_t(1)) + 1, lb_t(2), (ub_t(2)) - (lb_t(2)) + 1};
  V1<lg> l_within_bl{l_within_bl_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  { const int _e1 = cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i = cmpr.index_i(ic);
    j = cmpr.index_j(ic);
    l_within_bl(ic) = (height_half(i, j, (k + 1)) <= z_bl_top(i, j));
  } }
  return;
}

}  // namespace lfric::physics::cm
