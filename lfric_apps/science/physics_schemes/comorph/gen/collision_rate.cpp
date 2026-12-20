// collision_rate (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/collision_rate.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// collision_rate_cmpr (collision_rate.f90 lines 230-353)
void collision_rate_cmpr(int n_points, int nc, int* index_ic_p, float* q_cond_1_p, float* n_cond_2_p, float* r_cond_1_p, float* r_cond_2_p, float* wf_cond_1_p, float* wf_cond_2_p, float* delta_t_p, float* rho_dry_p, float* rho_wet_p, float rho_cond_1, float rho_cond_2, float area_coef_1, float area_coef_2, float* dq_col_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::cmpr_thresh;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> q_cond_1{q_cond_1_p, 1};
  V1<float> n_cond_2{n_cond_2_p, 1};
  V1<float> r_cond_1{r_cond_1_p, 1};
  V1<float> r_cond_2{r_cond_2_p, 1};
  V1<float> wf_cond_1{wf_cond_1_p, 1};
  V1<float> wf_cond_2{wf_cond_2_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V1<float> dq_col{dq_col_p, 1};
  const int i_q_cond_1 = 1;
  const int i_n_cond_2 = 2;
  const int i_r_cond_1 = 3;
  const int i_r_cond_2 = 4;
  const int i_wf_cond_1 = 5;
  const int i_wf_cond_2 = 6;
  const int i_delta_t = 7;
  const int i_rho_dry = 8;
  const int i_rho_wet = 9;
  const int i_dq_col = 10;
  const int n_args = 10;
  [[maybe_unused]] A2<float> args_cmpr;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if ((static_cast<float>(nc) > (cmpr_thresh * static_cast<float>(n_points)))) {
    collision_rate(n_points, ptr(q_cond_1), ptr(n_cond_2), ptr(r_cond_1), ptr(r_cond_2), ptr(wf_cond_1), ptr(wf_cond_2), ptr(delta_t), ptr(rho_dry), ptr(rho_wet), rho_cond_1, rho_cond_2, area_coef_1, area_coef_2, ptr(dq_col));
  } else {
    args_cmpr = A2<float>(1, nc, 1, n_args);
    { const int _e1 = nc;
    for (ic2 = 1; ic2 <= _e1; ++ic2) {
      ic = index_ic(ic2);
      args_cmpr(ic2, i_q_cond_1) = q_cond_1(ic);
      args_cmpr(ic2, i_n_cond_2) = n_cond_2(ic);
      args_cmpr(ic2, i_r_cond_1) = r_cond_1(ic);
      args_cmpr(ic2, i_r_cond_2) = r_cond_2(ic);
      args_cmpr(ic2, i_wf_cond_1) = wf_cond_1(ic);
      args_cmpr(ic2, i_wf_cond_2) = wf_cond_2(ic);
      args_cmpr(ic2, i_delta_t) = delta_t(ic);
      args_cmpr(ic2, i_rho_dry) = rho_dry(ic);
      args_cmpr(ic2, i_rho_wet) = rho_wet(ic);
    } }
    collision_rate(nc, &args_cmpr(args_cmpr.lb(1), i_q_cond_1), &args_cmpr(args_cmpr.lb(1), i_n_cond_2), &args_cmpr(args_cmpr.lb(1), i_r_cond_1), &args_cmpr(args_cmpr.lb(1), i_r_cond_2), &args_cmpr(args_cmpr.lb(1), i_wf_cond_1), &args_cmpr(args_cmpr.lb(1), i_wf_cond_2), &args_cmpr(args_cmpr.lb(1), i_delta_t), &args_cmpr(args_cmpr.lb(1), i_rho_dry), &args_cmpr(args_cmpr.lb(1), i_rho_wet), rho_cond_1, rho_cond_2, area_coef_1, area_coef_2, &args_cmpr(args_cmpr.lb(1), i_dq_col));
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      dq_col(ic) = zero;
    } }
    { const int _e3 = nc;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      ic = index_ic(ic2);
      dq_col(ic) = args_cmpr(ic2, i_dq_col);
    } }
    args_cmpr = decltype(args_cmpr)();
  }
  return;
}

// collision_rate (collision_rate.f90 lines 30-225)
void collision_rate(int n_points, float* q_cond_1_p, float* n_cond_2_p, float* r_cond_1_p, float* r_cond_2_p, float* wf_cond_1_p, float* wf_cond_2_p, float* delta_t_p, float* rho_dry_p, float* rho_wet_p, float rho_cond_1, float rho_cond_2, float area_coef_1, float area_coef_2, float* dq_col_p) {
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::six;
  using comorph_constants_mod::half;
  using comorph_constants_mod::four_thirds;
  using comorph_constants_mod::pi;
  using comorph_constants_mod::coef_wf_spread;
  using comorph_constants_mod::col_eff_coef;
  using comorph_constants_mod::kin_visc;
  using comorph_constants_mod::drag_coef_cond;
  V1<float> q_cond_1{q_cond_1_p, 1};
  V1<float> n_cond_2{n_cond_2_p, 1};
  V1<float> r_cond_1{r_cond_1_p, 1};
  V1<float> r_cond_2{r_cond_2_p, 1};
  V1<float> wf_cond_1{wf_cond_1_p, 1};
  V1<float> wf_cond_2{wf_cond_2_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V1<float> dq_col{dq_col_p, 1};
  const float coef_wf_spread_sq = (coef_wf_spread * coef_wf_spread);
  [[maybe_unused]] A1<float> def_rate(1, n_points);
  [[maybe_unused]] A1<float> coll_eff(1, n_points);
  [[maybe_unused]] A1<float> r_col(1, n_points);
  [[maybe_unused]] A1<float> w_col(1, n_points);
  [[maybe_unused]] float sqrt_area_coef_1 = uninit_value<float>();
  [[maybe_unused]] float sqrt_area_coef_2 = uninit_value<float>();
  [[maybe_unused]] float wf_diff = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    def_rate(ic) = ((((area_coef_1 * ((rho_wet(ic) / rho_cond_1))) * (((six * kin_visc) + (((half * drag_coef_cond) * r_cond_1(ic)) * wf_cond_2(ic))))) / ((four_thirds * fmax2((r_cond_1(ic) * r_cond_1(ic)), min_float)))) + (((area_coef_2 * ((rho_wet(ic) / rho_cond_2))) * (((six * kin_visc) + (((half * drag_coef_cond) * r_cond_2(ic)) * wf_cond_1(ic))))) / ((four_thirds * fmax2((r_cond_2(ic) * r_cond_2(ic)), min_float)))));
  } }
  sqrt_area_coef_1 = std::sqrt(area_coef_1);
  sqrt_area_coef_2 = std::sqrt(area_coef_2);
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    r_col(ic) = ((sqrt_area_coef_1 * r_cond_1(ic)) + (sqrt_area_coef_2 * r_cond_2(ic)));
  } }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    wf_diff = (wf_cond_2(ic) - wf_cond_1(ic));
    w_col(ic) = std::sqrt(((wf_diff * wf_diff) + ((coef_wf_spread_sq * wf_cond_1(ic)) * wf_cond_2(ic))));
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    coll_eff(ic) = std::exp((-((col_eff_coef * ((r_col(ic) / fmax2(w_col(ic), sqrt_min_float)))) * def_rate(ic))));
  } }
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    dq_col(ic) = ((((((((pi * r_col(ic)) * r_col(ic)) * w_col(ic)) * coll_eff(ic)) * n_cond_2(ic)) * rho_dry(ic)) * q_cond_1(ic)) * delta_t(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
