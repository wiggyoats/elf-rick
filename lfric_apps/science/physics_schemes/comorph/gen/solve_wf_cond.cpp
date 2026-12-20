// solve_wf_cond (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/solve_wf_cond.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/solve_wf_cond_mod.hpp"
#include "science/physics_schemes/comorph/gen/fall_out.hpp"
#include "science/physics_schemes/comorph/gen/set_cond_radius.hpp"
#include "science/physics_schemes/comorph/gen/fall_speed.hpp"
#include "science/physics_schemes/comorph/hand/brent_dekker_solve.hpp"

namespace lfric::physics::cm {

// solve_wf_cond (solve_wf_cond.f90 lines 132-326)
void solve_wf_cond(int n_points, int nc, int* index_ic_p, cond_params_type& cond_params, float* q_cond_p, float* n_cond_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* r_cond_p, float* wf_cond_p, float* resid_p) {
  using comorph_constants_mod::solve_wf_n_iter;
  using comorph_constants_mod::solve_wf_tolerance;
  using comorph_constants_mod::i_solve_wf_check_converge;
  using comorph_constants_mod::zero;
  using solve_wf_cond_mod::i_rho_cond;
  using solve_wf_cond_mod::i_area_coef;
  using solve_wf_cond_mod::i_r_min_cond;
  using solve_wf_cond_mod::i_q_cond;
  using solve_wf_cond_mod::i_n_cond;
  using solve_wf_cond_mod::i_rho_wet;
  using solve_wf_cond_mod::i_dt_over_lz;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  V1<float> n_cond{n_cond_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V1<float> dt_over_lz{dt_over_lz_p, 1};
  V1<float> q_loc_cond{q_loc_cond_p, 1};
  V1<float> r_cond{r_cond_p, 1};
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> resid{resid_p, 1};
  const int n_real_sca = 3;
  const int n_real_arr = 4;
  const int n_fields_cmpr = 7;
  const int i_q_loc_cond = 5;
  const int i_r_cond = 6;
  const int i_wf_cond = 7;
  [[maybe_unused]] A1<float> wf_cond_a(1, nc);
  [[maybe_unused]] A1<float> resid_a(1, nc);
  [[maybe_unused]] A1<float> wf_cond_b(1, nc);
  [[maybe_unused]] A1<float> resid_b(1, nc);
  [[maybe_unused]] A1<float> args_real_sca(1, n_real_sca);
  [[maybe_unused]] A2<float> args_real_arr(1, nc, 1, n_real_arr);
  [[maybe_unused]] A2<float> super_cmpr;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  args_real_sca(i_rho_cond) = cond_params.rho;
  args_real_sca(i_area_coef) = cond_params.area_coef;
  args_real_sca(i_r_min_cond) = cond_params.r_min;
  if ((nc == n_points)) {
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      wf_cond_b(ic) = wf_cond(ic);
      resid_b(ic) = resid(ic);
    } }
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      wf_cond_a(ic) = zero;
      resid_a(ic) = wf_cond(ic);
    } }
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      args_real_arr(ic, i_q_cond) = q_cond(ic);
      args_real_arr(ic, i_n_cond) = n_cond(ic);
      args_real_arr(ic, i_rho_wet) = rho_wet(ic);
      args_real_arr(ic, i_dt_over_lz) = dt_over_lz(ic);
    } }
    brent_dekker_solve(n_points, n_real_sca, n_real_arr, ptr(args_real_sca), ptr(args_real_arr), resid_of_wf_cond, solve_wf_n_iter, solve_wf_tolerance, i_solve_wf_check_converge, ptr(wf_cond_a), ptr(resid_a), ptr(wf_cond_b), ptr(resid_b), ptr(wf_cond));
    fall_out(n_points, ptr(wf_cond), ptr(dt_over_lz), ptr(q_cond), ptr(q_loc_cond));
    set_cond_radius(n_points, cond_params.r_min, cond_params.rho, ptr(q_loc_cond), ptr(n_cond), ptr(r_cond));
  } else {
    super_cmpr = A2<float>(1, nc, 1, n_fields_cmpr);
    { const int _e4 = nc;
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic(ic2);
      super_cmpr(ic2, i_q_cond) = q_cond(ic);
      super_cmpr(ic2, i_n_cond) = n_cond(ic);
      super_cmpr(ic2, i_rho_wet) = rho_wet(ic);
      super_cmpr(ic2, i_dt_over_lz) = dt_over_lz(ic);
      wf_cond_b(ic2) = wf_cond(ic);
      resid_b(ic2) = resid(ic);
      wf_cond_a(ic2) = zero;
      resid_a(ic2) = wf_cond(ic);
    } }
    { const int _e5 = n_real_arr;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = nc;
      for (ic2 = 1; ic2 <= _e6; ++ic2) {
        args_real_arr(ic2, i_field) = super_cmpr(ic2, i_field);
      } }
    } }
    brent_dekker_solve(nc, n_real_sca, n_real_arr, ptr(args_real_sca), ptr(args_real_arr), resid_of_wf_cond, solve_wf_n_iter, solve_wf_tolerance, i_solve_wf_check_converge, ptr(wf_cond_a), ptr(resid_a), ptr(wf_cond_b), ptr(resid_b), &super_cmpr(super_cmpr.lb(1), i_wf_cond));
    fall_out(nc, &super_cmpr(super_cmpr.lb(1), i_wf_cond), &super_cmpr(super_cmpr.lb(1), i_dt_over_lz), &super_cmpr(super_cmpr.lb(1), i_q_cond), &super_cmpr(super_cmpr.lb(1), i_q_loc_cond));
    set_cond_radius(nc, cond_params.r_min, cond_params.rho, &super_cmpr(super_cmpr.lb(1), i_q_loc_cond), &super_cmpr(super_cmpr.lb(1), i_n_cond), &super_cmpr(super_cmpr.lb(1), i_r_cond));
    { const int _e7 = nc;
    for (ic2 = 1; ic2 <= _e7; ++ic2) {
      ic = index_ic(ic2);
      wf_cond(ic) = super_cmpr(ic2, i_wf_cond);
      q_loc_cond(ic) = super_cmpr(ic2, i_q_loc_cond);
      r_cond(ic) = super_cmpr(ic2, i_r_cond);
    } }
    super_cmpr = decltype(super_cmpr)();
  }
  return;
}

// resid_of_wf_cond (solve_wf_cond.f90 lines 53-125)
void resid_of_wf_cond(int nc, int n_points, int n_real_sca, int n_real_arr, float* args_real_sca_p, float* args_real_arr_p, float* wf_cond_p, float* resid_p) {
  using solve_wf_cond_mod::i_rho_cond;
  using solve_wf_cond_mod::i_area_coef;
  using solve_wf_cond_mod::i_r_min_cond;
  using solve_wf_cond_mod::i_q_cond;
  using solve_wf_cond_mod::i_n_cond;
  using solve_wf_cond_mod::i_rho_wet;
  using solve_wf_cond_mod::i_dt_over_lz;
  V1<float> args_real_sca{args_real_sca_p, 1};
  V2<float> args_real_arr{args_real_arr_p, 1, (n_points), 1, (n_real_arr)};
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> resid{resid_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] A1<float> q_loc_cond(1, nc);
  [[maybe_unused]] A1<float> r_cond(1, nc);
  fall_out(nc, ptr(wf_cond), &args_real_arr(1, i_dt_over_lz), &args_real_arr(1, i_q_cond), ptr(q_loc_cond));
  set_cond_radius(nc, args_real_sca(i_r_min_cond), args_real_sca(i_rho_cond), ptr(q_loc_cond), &args_real_arr(1, i_n_cond), ptr(r_cond));
  fall_speed(nc, args_real_sca(i_area_coef), args_real_sca(i_rho_cond), &args_real_arr(1, i_rho_wet), ptr(r_cond), ptr(resid));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    resid(ic) = (resid(ic) - wf_cond(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
