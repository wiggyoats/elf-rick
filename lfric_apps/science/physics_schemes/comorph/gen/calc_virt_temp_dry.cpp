// calc_virt_temp_dry (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// calc_virt_temp_dry_3d (calc_virt_temp_dry.f90 lines 75-134)
void calc_virt_temp_dry_3d(int* lb_t_p, int* ub_t_p, double* temperature_p, int* lb_q_p, int* ub_q_p, double* q_vap_p, double* virt_temp_dry_p) {
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  V1<int> lb_t{lb_t_p, 1};
  V1<int> ub_t{ub_t_p, 1};
  V3<double> temperature{temperature_p, lb_t(1), (ub_t(1)) - (lb_t(1)) + 1, lb_t(2), (ub_t(2)) - (lb_t(2)) + 1, lb_t(3), (ub_t(3)) - (lb_t(3)) + 1};
  V1<int> lb_q{lb_q_p, 1};
  V1<int> ub_q{ub_q_p, 1};
  V3<double> q_vap{q_vap_p, lb_q(1), (ub_q(1)) - (lb_q(1)) + 1, lb_q(2), (ub_q(2)) - (lb_q(2)) + 1, lb_q(3), (ub_q(3)) - (lb_q(3)) + 1};
  V3<double> virt_temp_dry{virt_temp_dry_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  const double one = 1.0;
  [[maybe_unused]] double r_vap_on_r_dry = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  r_vap_on_r_dry = (static_cast<double>(r_vap) / static_cast<double>(r_dry));
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    { const int _e2 = ny_full;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = nx_full;
      for (i = 1; i <= _e3; ++i) {
        virt_temp_dry(i, j, k) = (temperature(i, j, k) * ((one + (r_vap_on_r_dry * q_vap(i, j, k)))));
      } }
    } }
  } }
  return;
}

// calc_virt_temp_dry (calc_virt_temp_dry.f90 lines 33-70)
void calc_virt_temp_dry(int n_points, float* temperature_p, float* q_vap_p, float* virt_temp_dry_p) {
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> virt_temp_dry{virt_temp_dry_p, 1};
  const float one = 1.0f;
  [[maybe_unused]] float r_vap_on_r_dry = uninit_value<float>();
  [[maybe_unused]] int i = uninit_value<int>();
  r_vap_on_r_dry = (r_vap / r_dry);
  { const int _e1 = n_points;
  for (i = 1; i <= _e1; ++i) {
    virt_temp_dry(i) = (temperature(i) * ((one + (r_vap_on_r_dry * q_vap(i)))));
  } }
  return;
}

}  // namespace lfric::physics::cm
