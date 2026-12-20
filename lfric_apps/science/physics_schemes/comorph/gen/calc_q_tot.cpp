// calc_q_tot (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// calc_q_tot_2d (calc_q_tot.f90 lines 92-209)
void calc_q_tot_2d(int* lb_v_p, int* ub_v_p, double* q_vap_p, int* lb_l_p, int* ub_l_p, double* q_cl_p, int* lb_r_p, int* ub_r_p, double* q_rain_p, int* lb_f_p, int* ub_f_p, double* q_cf_p, int* lb_s_p, int* ub_s_p, double* q_snow_p, int* lb_g_p, int* ub_g_p, double* q_graup_p, double* q_tot_p) {
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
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
  V2<double> q_tot{q_tot_p, 1, (nx_full), 1, (ny_full)};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  { const int _e1 = ny_full;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = nx_full;
    for (i = 1; i <= _e2; ++i) {
      q_tot(i, j) = q_cl(i, j);
    } }
  } }
  if (l_cv_rain) {
    { const int _e3 = ny_full;
    for (j = 1; j <= _e3; ++j) {
      { const int _e4 = nx_full;
      for (i = 1; i <= _e4; ++i) {
        q_tot(i, j) = (q_tot(i, j) + q_rain(i, j));
      } }
    } }
  }
  if (l_cv_cf) {
    { const int _e5 = ny_full;
    for (j = 1; j <= _e5; ++j) {
      { const int _e6 = nx_full;
      for (i = 1; i <= _e6; ++i) {
        q_tot(i, j) = (q_tot(i, j) + q_cf(i, j));
      } }
    } }
  }
  if (l_cv_snow) {
    { const int _e7 = ny_full;
    for (j = 1; j <= _e7; ++j) {
      { const int _e8 = nx_full;
      for (i = 1; i <= _e8; ++i) {
        q_tot(i, j) = (q_tot(i, j) + q_snow(i, j));
      } }
    } }
  }
  if (l_cv_graup) {
    { const int _e9 = ny_full;
    for (j = 1; j <= _e9; ++j) {
      { const int _e10 = nx_full;
      for (i = 1; i <= _e10; ++i) {
        q_tot(i, j) = (q_tot(i, j) + q_graup(i, j));
      } }
    } }
  }
  { const int _e11 = ny_full;
  for (j = 1; j <= _e11; ++j) {
    { const int _e12 = nx_full;
    for (i = 1; i <= _e12; ++i) {
      q_tot(i, j) = (q_tot(i, j) + q_vap(i, j));
    } }
  } }
  return;
}

// calc_q_tot (calc_q_tot.f90 lines 37-86)
void calc_q_tot(int n_points, int n_points_super, float* q_vap_p, float* q_cond_super_p, float* q_tot_p) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::zero;
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond_super{q_cond_super_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> q_tot{q_tot_p, 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  { const int _e1 = n_points;
  for (i = 1; i <= _e1; ++i) {
    q_tot(i) = zero;
  } }
  { const int _e2 = n_cond_species;
  for (i_cond = 1; i_cond <= _e2; ++i_cond) {
    { const int _e3 = n_points;
    for (i = 1; i <= _e3; ++i) {
      q_tot(i) = (q_tot(i) + q_cond_super(i, i_cond));
    } }
  } }
  { const int _e4 = n_points;
  for (i = 1; i <= _e4; ++i) {
    q_tot(i) = (q_tot(i) + q_vap(i));
  } }
  return;
}

}  // namespace lfric::physics::cm
