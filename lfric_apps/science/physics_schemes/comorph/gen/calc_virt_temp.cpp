// calc_virt_temp (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"

namespace lfric::physics::cm {

// calc_virt_temp_3d (calc_virt_temp.f90 lines 95-191)
void calc_virt_temp_3d(int* lb_t_p, int* ub_t_p, double* temperature_p, int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, double* virt_temp_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  V1<int> lb_t{lb_t_p, 1};
  V1<int> ub_t{ub_t_p, 1};
  V3<double> temperature{temperature_p, lb_t(1), (lb_t(1)) - (lb_t(1)) + 1, lb_t(2), (lb_t(2)) - (lb_t(2)) + 1, lb_t(3), (lb_t(3)) - (lb_t(3)) + 1};
  V1<int> lb_v{lb_v_p, 1};
  V1<int> ub_v{ub_v_p, 1};
  V3<double> q_vap{q_vap_p, lb_v(1), (ub_v(1)) - (lb_v(1)) + 1, lb_v(2), (ub_v(2)) - (lb_v(2)) + 1, lb_v(3), (ub_v(3)) - (lb_v(3)) + 1};
  V1<int> lb_l{lb_l_p, 1};
  V1<int> ub_l{ub_l_p, 1};
  V3<double> q_cl{q_cl_p, lb_l(1), (ub_l(1)) - (lb_l(1)) + 1, lb_l(2), (ub_l(2)) - (lb_l(2)) + 1, lb_l(3), (ub_l(3)) - (lb_l(3)) + 1};
  V1<int> lb_r{lb_r_p, 1};
  V1<int> ub_r{ub_r_p, 1};
  V3<double> q_rain{q_rain_p, lb_r(1), (ub_r(1)) - (lb_r(1)) + 1, lb_r(2), (ub_r(2)) - (lb_r(2)) + 1, lb_r(3), (ub_r(3)) - (lb_r(3)) + 1};
  V1<int> lb_f{lb_f_p, 1};
  V1<int> ub_f{ub_f_p, 1};
  V3<double> q_cf{q_cf_p, lb_f(1), (ub_f(1)) - (lb_f(1)) + 1, lb_f(2), (ub_f(2)) - (lb_f(2)) + 1, lb_f(3), (ub_f(3)) - (lb_f(3)) + 1};
  V1<int> lb_s{lb_s_p, 1};
  V1<int> ub_s{ub_s_p, 1};
  V3<double> q_snow{q_snow_p, lb_s(1), (ub_s(1)) - (lb_s(1)) + 1, lb_s(2), (ub_s(2)) - (lb_s(2)) + 1, lb_s(3), (ub_s(3)) - (lb_s(3)) + 1};
  V1<int> lb_g{lb_g_p, 1};
  V1<int> ub_g{ub_g_p, 1};
  V3<double> q_graup{q_graup_p, lb_g(1), (ub_g(1)) - (lb_g(1)) + 1, lb_g(2), (ub_g(2)) - (lb_g(2)) + 1, lb_g(3), (ub_g(3)) - (lb_g(3)) + 1};
  V3<double> virt_temp{virt_temp_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  const double one = 1.0;
  [[maybe_unused]] A2<double> q_tot(1, nx_full, 1, ny_full);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  calc_virt_temp_dry_3d(ptr(lb_t), ptr(ub_t), ptr(temperature), ptr(lb_v), ptr(ub_v), ptr(q_vap), ptr(virt_temp));
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    calc_q_tot_2d(&lb_v(1), &ub_v(1), &q_vap(lb_v(1), lb_v(2), k), &lb_l(1), &ub_l(1), &q_cl(lb_l(1), lb_l(2), k), &lb_r(1), &ub_r(1), &q_rain(lb_r(1), lb_r(2), k), &lb_f(1), &ub_f(1), &q_cf(lb_f(1), lb_f(2), k), &lb_s(1), &ub_s(1), &q_snow(lb_s(1), lb_s(2), k), &lb_g(1), &ub_g(1), &q_graup(lb_g(1), lb_g(2), k), ptr(q_tot));
    { const int _e2 = ny_full;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = nx_full;
      for (i = 1; i <= _e3; ++i) {
        virt_temp(i, j, k) = (virt_temp(i, j, k) / ((one + q_tot(i, j))));
      } }
    } }
  } }
  return;
}

// calc_virt_temp (calc_virt_temp.f90 lines 34-89)
void calc_virt_temp(int n_points, int n_points_super, float* temperature_p, float* q_vap_p, float* q_cond_super_p, float* virt_temp_p) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::one;
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond_super{q_cond_super_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> virt_temp{virt_temp_p, 1};
  [[maybe_unused]] A1<float> q_tot(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  calc_virt_temp_dry(n_points, ptr(temperature), ptr(q_vap), ptr(virt_temp));
  calc_q_tot(n_points, n_points_super, ptr(q_vap), ptr(q_cond_super), ptr(q_tot));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    virt_temp(ic) = (virt_temp(ic) / ((one + q_tot(ic))));
  } }
  return;
}

}  // namespace lfric::physics::cm
