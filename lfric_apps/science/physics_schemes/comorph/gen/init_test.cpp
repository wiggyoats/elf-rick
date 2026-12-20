// init_test (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/init_test.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/test_unstable.hpp"

namespace lfric::physics::cm {

// init_test (init_test.f90 lines 37-185)
void init_test(grid_type& grid, fields_type& fields, double* virt_temp_p, lg* l_init_poss_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  V3<double> virt_temp{virt_temp_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<lg> l_init_poss{l_init_poss_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_init) - (k_bot_conv) + 1};
  [[maybe_unused]] A1<int> lb_z(1, 3);
  [[maybe_unused]] A1<int> ub_z(1, 3);
  [[maybe_unused]] A1<int> lb_p(1, 3);
  [[maybe_unused]] A1<int> ub_p(1, 3);
  [[maybe_unused]] A1<int> lb_v(1, 3);
  [[maybe_unused]] A1<int> ub_v(1, 3);
  [[maybe_unused]] A1<int> lb_l(1, 3);
  [[maybe_unused]] A1<int> ub_l(1, 3);
  [[maybe_unused]] A1<int> lb_r(1, 3);
  [[maybe_unused]] A1<int> ub_r(1, 3);
  [[maybe_unused]] A1<int> lb_f(1, 3);
  [[maybe_unused]] A1<int> ub_f(1, 3);
  [[maybe_unused]] A1<int> lb_s(1, 3);
  [[maybe_unused]] A1<int> ub_s(1, 3);
  [[maybe_unused]] A1<int> lb_g(1, 3);
  [[maybe_unused]] A1<int> ub_g(1, 3);
  [[maybe_unused]] A1<int> lb_t(1, 3);
  [[maybe_unused]] A1<int> ub_t(1, 3);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  for (int _i1 = 1; _i1 <= 3; ++_i1)
    lb_z(_i1) = grid.height_full.lb(_i1 - (1) + 1);
  for (int _i2 = 1; _i2 <= 3; ++_i2)
    ub_z(_i2) = grid.height_full.ub(_i2 - (1) + 1);
  for (int _i3 = 1; _i3 <= 3; ++_i3)
    lb_p(_i3) = grid.pressure_full.lb(_i3 - (1) + 1);
  for (int _i4 = 1; _i4 <= 3; ++_i4)
    ub_p(_i4) = grid.pressure_full.ub(_i4 - (1) + 1);
  for (int _i5 = 1; _i5 <= 3; ++_i5)
    lb_v(_i5) = fields.q_vap.lb(_i5 - (1) + 1);
  for (int _i6 = 1; _i6 <= 3; ++_i6)
    ub_v(_i6) = fields.q_vap.ub(_i6 - (1) + 1);
  for (int _i7 = 1; _i7 <= 3; ++_i7)
    lb_l(_i7) = fields.q_cl.lb(_i7 - (1) + 1);
  for (int _i8 = 1; _i8 <= 3; ++_i8)
    ub_l(_i8) = fields.q_cl.ub(_i8 - (1) + 1);
  for (int _i9 = 1; _i9 <= 3; ++_i9)
    lb_r(_i9) = fields.q_rain.lb(_i9 - (1) + 1);
  for (int _i10 = 1; _i10 <= 3; ++_i10)
    ub_r(_i10) = fields.q_rain.ub(_i10 - (1) + 1);
  for (int _i11 = 1; _i11 <= 3; ++_i11)
    lb_f(_i11) = fields.q_cf.lb(_i11 - (1) + 1);
  for (int _i12 = 1; _i12 <= 3; ++_i12)
    ub_f(_i12) = fields.q_cf.ub(_i12 - (1) + 1);
  for (int _i13 = 1; _i13 <= 3; ++_i13)
    lb_s(_i13) = fields.q_snow.lb(_i13 - (1) + 1);
  for (int _i14 = 1; _i14 <= 3; ++_i14)
    ub_s(_i14) = fields.q_snow.ub(_i14 - (1) + 1);
  for (int _i15 = 1; _i15 <= 3; ++_i15)
    lb_g(_i15) = fields.q_graup.lb(_i15 - (1) + 1);
  for (int _i16 = 1; _i16 <= 3; ++_i16)
    ub_g(_i16) = fields.q_graup.ub(_i16 - (1) + 1);
  for (int _i17 = 1; _i17 <= 3; ++_i17)
    lb_t(_i17) = fields.temperature.lb(_i17 - (1) + 1);
  for (int _i18 = 1; _i18 <= 3; ++_i18)
    ub_t(_i18) = fields.temperature.ub(_i18 - (1) + 1);
  { const int _e19 = k_top_init;
  for (k = k_bot_conv; k <= _e19; ++k) {
    { const int _e20 = ny_full;
    for (j = 1; j <= _e20; ++j) {
      { const int _e21 = nx_full;
      for (i = 1; i <= _e21; ++i) {
        l_init_poss(i, j, k) = false;
      } }
    } }
    if ((k < k_top_conv)) {
      test_unstable(&virt_temp(1, 1, k), &virt_temp(1, 1, (k + 1)), &lb_z(1), &ub_z(1), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), k), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), (k + 1)), &lb_p(1), &ub_p(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), (k + 1)), &lb_v(1), &ub_v(1), &fields.q_vap(fields.q_vap.lb(1), fields.q_vap.lb(2), k), &lb_l(1), &ub_l(1), &fields.q_cl(fields.q_cl.lb(1), fields.q_cl.lb(2), k), &lb_r(1), &ub_r(1), &fields.q_rain(fields.q_rain.lb(1), fields.q_rain.lb(2), k), &lb_f(1), &ub_f(1), &fields.q_cf(fields.q_cf.lb(1), fields.q_cf.lb(2), k), &lb_s(1), &ub_s(1), &fields.q_snow(fields.q_snow.lb(1), fields.q_snow.lb(2), k), &lb_g(1), &ub_g(1), &fields.q_graup(fields.q_graup.lb(1), fields.q_graup.lb(2), k), &lb_t(1), &ub_t(1), &fields.temperature(fields.temperature.lb(1), fields.temperature.lb(2), k), &l_init_poss(1, 1, k));
    }
    if ((k > k_bot_conv)) {
      test_unstable(&virt_temp(1, 1, k), &virt_temp(1, 1, (k - 1)), &lb_z(1), &ub_z(1), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), k), &grid.height_full(grid.height_full.lb(1), grid.height_full.lb(2), (k - 1)), &lb_p(1), &ub_p(1), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), k), &grid.pressure_full(grid.pressure_full.lb(1), grid.pressure_full.lb(2), (k - 1)), &lb_v(1), &ub_v(1), &fields.q_vap(fields.q_vap.lb(1), fields.q_vap.lb(2), k), &lb_l(1), &ub_l(1), &fields.q_cl(fields.q_cl.lb(1), fields.q_cl.lb(2), k), &lb_r(1), &ub_r(1), &fields.q_rain(fields.q_rain.lb(1), fields.q_rain.lb(2), k), &lb_f(1), &ub_f(1), &fields.q_cf(fields.q_cf.lb(1), fields.q_cf.lb(2), k), &lb_s(1), &ub_s(1), &fields.q_snow(fields.q_snow.lb(1), fields.q_snow.lb(2), k), &lb_g(1), &ub_g(1), &fields.q_graup(fields.q_graup.lb(1), fields.q_graup.lb(2), k), &lb_t(1), &ub_t(1), &fields.temperature(fields.temperature.lb(1), fields.temperature.lb(2), k), &l_init_poss(1, 1, k));
    }
    moist_test(&lb_l(1), &ub_l(1), &fields.q_cl(fields.q_cl.lb(1), fields.q_cl.lb(2), k), &l_init_poss(1, 1, k));
    if (l_cv_rain) {
      moist_test(&lb_r(1), &ub_r(1), &fields.q_rain(fields.q_rain.lb(1), fields.q_rain.lb(2), k), &l_init_poss(1, 1, k));
    }
    if (l_cv_cf) {
      moist_test(&lb_f(1), &ub_f(1), &fields.q_cf(fields.q_cf.lb(1), fields.q_cf.lb(2), k), &l_init_poss(1, 1, k));
    }
    if (l_cv_snow) {
      moist_test(&lb_s(1), &ub_s(1), &fields.q_snow(fields.q_snow.lb(1), fields.q_snow.lb(2), k), &l_init_poss(1, 1, k));
    }
    if (l_cv_graup) {
      moist_test(&lb_g(1), &ub_g(1), &fields.q_graup(fields.q_graup.lb(1), fields.q_graup.lb(2), k), &l_init_poss(1, 1, k));
    }
  } }
  return;
}

// moist_test (init_test.f90 lines 195-218)
void moist_test(int* lb_p, int* ub_p, double* qc_p, lg* l_init_poss_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  V1<int> lb{lb_p, 1};
  V1<int> ub{ub_p, 1};
  V2<double> qc{qc_p, lb(1), (ub(1)) - (lb(1)) + 1, lb(2), (ub(2)) - (lb(2)) + 1};
  V2<lg> l_init_poss{l_init_poss_p, 1, (nx_full), 1, (ny_full)};
  const double zero = 0.0;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  { const int _e1 = ny_full;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = nx_full;
    for (i = 1; i <= _e2; ++i) {
      l_init_poss(i, j) = (l_init_poss(i, j) || (qc(i, j) > zero));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
