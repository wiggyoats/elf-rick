// calc_pressure_incr_diag (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_pressure_incr_diag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// calc_pressure_incr_diag (calc_pressure_incr_diag.f90 lines 41-98)
void calc_pressure_incr_diag(cmpr_type& cmpr, int* lb_p_p, int* ub_p_p, int* lb_d_p, int* ub_d_p, int ij_first, int ij_last, int k, int* k2_p, int* ij_p, float* frac_k2_from_k_p, double* pressure_p, double* pressure_incr_env_p) {
  V1<int> lb_p{lb_p_p, 1};
  V1<int> ub_p{ub_p_p, 1};
  V1<int> lb_d{lb_d_p, 1};
  V1<int> ub_d{ub_d_p, 1};
  V1<int> k2{k2_p, ij_first};
  V1<int> ij{ij_p, 1};
  V1<float> frac_k2_from_k{frac_k2_from_k_p, 1};
  V3<double> pressure{pressure_p, lb_p(1), (ub_p(1)) - (lb_p(1)) + 1, lb_p(2), (ub_p(2)) - (lb_p(2)) + 1, lb_p(3), (ub_p(3)) - (lb_p(3)) + 1};
  V3<double> pressure_incr_env{pressure_incr_env_p, lb_d(1), (ub_d(1)) - (lb_d(1)) + 1, lb_d(2), (ub_d(2)) - (lb_d(2)) + 1, lb_d(3), (ub_d(3)) - (lb_d(3)) + 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  { const int _e1 = cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i = cmpr.index_i(ic);
    j = cmpr.index_j(ic);
    pressure_incr_env(i, j, k2(ij(ic))) = (pressure_incr_env(i, j, k2(ij(ic))) + (pressure(i, j, k) * static_cast<double>(frac_k2_from_k(ic))));
  } }
  return;
}

}  // namespace lfric::physics::cm
