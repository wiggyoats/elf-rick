// dry_adiabat (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// dry_adiabat_2d (dry_adiabat.f90 lines 174-357)
void dry_adiabat_2d(int* lb_p_p, int* ub_p_p, double* pressure_1_p, double* pressure_2_p, int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, double* temperature_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::l_approx_dry_adiabat;
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  using comorph_constants_mod::cp_dry;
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
  V2<double> temperature{temperature_p, 1, (nx_full), 1, (ny_full)};
  const int n_iter = 10;
  const double max_dp_over_p = 0.15;
  const double one = 1.0;
  [[maybe_unused]] A2<double> exner_ratio(1, nx_full, 1, ny_full);
  [[maybe_unused]] A2<double> cp_tot(1, nx_full, 1, ny_full);
  [[maybe_unused]] A2<double> dp_over_p(1, nx_full, 1, ny_full);
  [[maybe_unused]] A2<double> r_over_cp(1, nx_full, 1, ny_full);
  [[maybe_unused]] A2<double> term(1, nx_full, 1, ny_full);
  [[maybe_unused]] double fac = uninit_value<double>();
  [[maybe_unused]] double n_real = uninit_value<double>();
  [[maybe_unused]] double r_dry_p = uninit_value<double>();
  [[maybe_unused]] double r_vap_p = uninit_value<double>();
  [[maybe_unused]] double cp_dry_p = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  r_dry_p = static_cast<double>(r_dry);
  r_vap_p = static_cast<double>(r_vap);
  cp_dry_p = static_cast<double>(cp_dry);
  { const int _e1 = ny_full;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = nx_full;
    for (i = 1; i <= _e2; ++i) {
      dp_over_p(i, j) = ((pressure_2(i, j) / pressure_1(i, j)) - one);
      term(i, j) = one;
      exner_ratio(i, j) = one;
    } }
  } }
  if (l_approx_dry_adiabat) {
    r_over_cp(1, 1) = (r_dry_p / cp_dry_p);
    { const int _e3 = n_iter;
    for (n = 1; n <= _e3; ++n) {
      n_real = static_cast<double>(n);
      fac = (((r_over_cp(1, 1) - ((n_real - one)))) / n_real);
      { const int _e4 = ny_full;
      for (j = 1; j <= _e4; ++j) {
        { const int _e5 = nx_full;
        for (i = 1; i <= _e5; ++i) {
          term(i, j) = ((term(i, j) * fac) * dp_over_p(i, j));
          exner_ratio(i, j) = (exner_ratio(i, j) + term(i, j));
        } }
      } }
    } }
    { const int _e6 = ny_full;
    for (j = 1; j <= _e6; ++j) {
      { const int _e7 = nx_full;
      for (i = 1; i <= _e7; ++i) {
        if ((std::abs(dp_over_p(i, j)) > max_dp_over_p)) {
          exner_ratio(i, j) = frpow(((one + dp_over_p(i, j))), r_over_cp(1, 1));
        }
      } }
    } }
  } else {
    throw std::runtime_error("dry_adiabat_2d: lines 313-344 not ported (not run in the BOMEX reference)");
  }
  { const int _e8 = ny_full;
  for (j = 1; j <= _e8; ++j) {
    { const int _e9 = nx_full;
    for (i = 1; i <= _e9; ++i) {
      temperature(i, j) = (temperature(i, j) * exner_ratio(i, j));
    } }
  } }
  return;
}

// dry_adiabat (dry_adiabat.f90 lines 34-169)
void dry_adiabat(int n_points, int n_points_cond, float* pressure_1_p, float* pressure_2_p, float* q_vap_p, float* q_cond_super_p, float* temperature_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::l_approx_dry_adiabat;
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::cp_dry;
  V1<float> pressure_1{pressure_1_p, 1};
  V1<float> pressure_2{pressure_2_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond_super{q_cond_super_p, 1, (n_points_cond), 1, (n_cond_species)};
  V1<float> temperature{temperature_p, 1};
  const int n_iter = 5;
  const float max_dp_over_p = 0.15f;
  [[maybe_unused]] A1<float> exner_ratio(1, n_points);
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> dp_over_p(1, n_points);
  [[maybe_unused]] A1<float> r_over_cp(1, n_points);
  [[maybe_unused]] A1<float> term(1, n_points);
  [[maybe_unused]] float fac = uninit_value<float>();
  [[maybe_unused]] float n_real = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    dp_over_p(ic) = ((pressure_2(ic) / pressure_1(ic)) - one);
    term(ic) = one;
    exner_ratio(ic) = one;
  } }
  if (l_approx_dry_adiabat) {
    r_over_cp(1) = (r_dry / cp_dry);
    { const int _e2 = n_iter;
    for (n = 1; n <= _e2; ++n) {
      n_real = static_cast<float>(n);
      fac = (((r_over_cp(1) - ((n_real - one)))) / n_real);
      { const int _e3 = n_points;
      for (ic = 1; ic <= _e3; ++ic) {
        term(ic) = ((term(ic) * fac) * dp_over_p(ic));
        exner_ratio(ic) = (exner_ratio(ic) + term(ic));
      } }
    } }
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      if ((std::abs(dp_over_p(ic)) > max_dp_over_p)) {
        exner_ratio(ic) = frpow(((one + dp_over_p(ic))), r_over_cp(1));
      }
    } }
  } else {
    throw std::runtime_error("dry_adiabat: lines 135-158 not ported (not run in the BOMEX reference)");
  }
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    temperature(ic) = (temperature(ic) * exner_ratio(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
