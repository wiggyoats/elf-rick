// test_unstable (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/test_unstable.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"

namespace lfric::physics::cm {

// test_unstable (test_unstable.f90 lines 29-141)
void test_unstable(double* virt_temp_1_p, double* virt_temp_2_p, int* lb_z_p, int* ub_z_p, double* height_1_p, double* height_2_p, int* lb_p_p, int* ub_p_p, double* pressure_1_p, double* pressure_2_p, int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, int* lb_t_p, int* ub_t_p, double* temperature_p, lg* l_init_poss_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::gravity;
  V2<double> virt_temp_1{virt_temp_1_p, 1, (nx_full), 1, (ny_full)};
  V2<double> virt_temp_2{virt_temp_2_p, 1, (nx_full), 1, (ny_full)};
  V1<int> lb_z{lb_z_p, 1};
  V1<int> ub_z{ub_z_p, 1};
  V2<double> height_1{height_1_p, lb_z(1), (ub_z(1)) - (lb_z(1)) + 1, lb_z(2), (ub_z(2)) - (lb_z(2)) + 1};
  V2<double> height_2{height_2_p, lb_z(1), (ub_z(1)) - (lb_z(1)) + 1, lb_z(2), (ub_z(2)) - (lb_z(2)) + 1};
  V1<int> lb_p{lb_p_p, 1};
  V1<int> ub_p{ub_p_p, 1};
  V2<double> pressure_1{pressure_1_p, lb_p(1), (ub_p(1)) - (lb_p(1)) + 1, lb_p(2), (ub_p(2)) - (lb_p(2)) + 1};
  V2<double> pressure_2{pressure_2_p, lb_p(1), (ub_p(1)) - (lb_p(1)) + 1, lb_p(2), (ub_p(2)) - (lb_p(2)) + 1};
  V1<int> lb_v{lb_v_p, 1};
  V1<int> ub_v{ub_v_p, 1};
  V2<double> q_vap{q_vap_p, lb_v(1), (ub_v(1)) - (lb_v(1)) + 1, lb_v(2), (ub_v(2)) - (lb_v(2)) + 1};
  V1<int> lb_l{lb_l_p, 1};
  V1<int> ub_l{ub_l_p, 1};
  V2<double> q_cl{q_cl_p, lb_l(1), (ub_l(1)) - (lb_l(1)) + 1, lb_l(2), (ub_l(2)) - (lb_l(2)) + 1};
  V1<int> lb_r{lb_r_p, 1};
  V1<int> ub_r{ub_r_p, 1};
  V2<double> q_rain{q_rain_p, lb_r(1), (ub_r(1)) - (lb_r(1)) + 1, lb_r(2), (ub_r(2)) - (lb_r(2)) + 1};
  V1<int> lb_f{lb_f_p, 1};
  V1<int> ub_f{ub_f_p, 1};
  V2<double> q_cf{q_cf_p, lb_f(1), (ub_f(1)) - (lb_f(1)) + 1, lb_f(2), (ub_f(2)) - (lb_f(2)) + 1};
  V1<int> lb_s{lb_s_p, 1};
  V1<int> ub_s{ub_s_p, 1};
  V2<double> q_snow{q_snow_p, lb_s(1), (ub_s(1)) - (lb_s(1)) + 1, lb_s(2), (ub_s(2)) - (lb_s(2)) + 1};
  V1<int> lb_g{lb_g_p, 1};
  V1<int> ub_g{ub_g_p, 1};
  V2<double> q_graup{q_graup_p, lb_g(1), (ub_g(1)) - (lb_g(1)) + 1, lb_g(2), (ub_g(2)) - (lb_g(2)) + 1};
  V1<int> lb_t{lb_t_p, 1};
  V1<int> ub_t{ub_t_p, 1};
  V2<double> temperature{temperature_p, lb_t(1), (ub_t(1)) - (lb_t(1)) + 1, lb_t(2), (ub_t(2)) - (lb_t(2)) + 1};
  V2<lg> l_init_poss{l_init_poss_p, 1, (nx_full), 1, (ny_full)};
  const double zero_p = 0.0;
  [[maybe_unused]] A2<double> virt_temp_test(1, nx_full, 1, ny_full);
  [[maybe_unused]] A2<double> nsq_dry(1, nx_full, 1, ny_full);
  [[maybe_unused]] double gravity_p = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  gravity_p = static_cast<double>(gravity);
  { const int _e1 = ny_full;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = nx_full;
    for (i = 1; i <= _e2; ++i) {
      virt_temp_test(i, j) = temperature(i, j);
    } }
  } }
  dry_adiabat_2d(ptr(lb_p), ptr(ub_p), ptr(pressure_1), ptr(pressure_2), ptr(lb_v), ptr(ub_v), ptr(q_vap), ptr(lb_l), ptr(ub_l), ptr(q_cl), ptr(lb_r), ptr(ub_r), ptr(q_rain), ptr(lb_f), ptr(ub_f), ptr(q_cf), ptr(lb_s), ptr(ub_s), ptr(q_snow), ptr(lb_g), ptr(ub_g), ptr(q_graup), ptr(virt_temp_test));
  { const int _e3 = ny_full;
  for (j = 1; j <= _e3; ++j) {
    { const int _e4 = nx_full;
    for (i = 1; i <= _e4; ++i) {
      virt_temp_test(i, j) = ((virt_temp_test(i, j) * virt_temp_1(i, j)) / temperature(i, j));
      nsq_dry(i, j) = ((((gravity_p / virt_temp_2(i, j))) * ((virt_temp_2(i, j) - virt_temp_test(i, j)))) / ((height_2(i, j) - height_1(i, j))));
    } }
  } }
  { const int _e5 = ny_full;
  for (j = 1; j <= _e5; ++j) {
    { const int _e6 = nx_full;
    for (i = 1; i <= _e6; ++i) {
      l_init_poss(i, j) = (l_init_poss(i, j) || (nsq_dry(i, j) < zero_p));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
