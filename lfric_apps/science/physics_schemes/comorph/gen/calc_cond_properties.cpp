// calc_cond_properties (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_cond_properties.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_cond_radius.hpp"
#include "science/physics_schemes/comorph/gen/fall_speed.hpp"
#include "science/physics_schemes/comorph/gen/fall_out.hpp"
#include "science/physics_schemes/comorph/gen/solve_wf_cond.hpp"
#include "science/physics_schemes/comorph/gen/calc_kqkt.hpp"

namespace lfric::physics::cm {

// calc_cond_properties_cmpr (calc_cond_properties.f90 lines 193-350)
void calc_cond_properties_cmpr(int n_points, int nc, int* index_ic_p, cond_params_type& cond_params, float* ref_temp_p, float* q_cond_p, float* rho_dry_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* kq_cond_p, float* kt_cond_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::cmpr_thresh;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V1<float> dt_over_lz{dt_over_lz_p, 1};
  V1<float> q_loc_cond{q_loc_cond_p, 1};
  V1<float> n_cond{n_cond_p, 1};
  V1<float> r_cond{r_cond_p, 1};
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> kq_cond{kq_cond_p, 1};
  V1<float> kt_cond{kt_cond_p, 1};
  const int i_ref_temp = 1;
  const int i_q_cond = 2;
  const int i_rho_dry = 3;
  const int i_rho_wet = 4;
  const int i_dt_over_lz = 5;
  const int i_q_loc_cond = 6;
  const int i_n_cond = 7;
  const int i_r_cond = 8;
  const int i_wf_cond = 9;
  const int i_kq_cond = 10;
  const int i_kt_cond = 11;
  const int n_args = 11;
  [[maybe_unused]] A2<float> args_cmpr;
  [[maybe_unused]] int nc_null = uninit_value<int>();
  [[maybe_unused]] A1<int> index_null;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if ((static_cast<float>(nc) > (cmpr_thresh * static_cast<float>(n_points)))) {
    calc_cond_properties(n_points, cond_params, ptr(ref_temp), ptr(q_cond), ptr(rho_dry), ptr(rho_wet), ptr(dt_over_lz), ptr(q_loc_cond), ptr(n_cond), ptr(r_cond), ptr(wf_cond), ptr(kq_cond), ptr(kt_cond));
    if ((nc < n_points)) {
      index_null = A1<int>(1, (n_points - nc));
      nc_null = 0;
      { const int _e1 = n_points;
      for (ic = 1; ic <= _e1; ++ic) {
        if ((!(q_cond(ic) > zero))) {
          nc_null = (nc_null + 1);
          index_null(nc_null) = ic;
        }
      } }
      { const int _e2 = nc_null;
      for (ic2 = 1; ic2 <= _e2; ++ic2) {
        ic = index_null(ic2);
        q_loc_cond(ic) = zero;
        n_cond(ic) = zero;
        r_cond(ic) = zero;
        wf_cond(ic) = zero;
        kq_cond(ic) = zero;
        kt_cond(ic) = zero;
      } }
      index_null = decltype(index_null)();
    }
  } else {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      q_loc_cond(ic) = zero;
      n_cond(ic) = zero;
      r_cond(ic) = zero;
      wf_cond(ic) = zero;
      kq_cond(ic) = zero;
      kt_cond(ic) = zero;
    } }
    if ((nc > 0)) {
      args_cmpr = A2<float>(1, nc, 1, n_args);
      { const int _e4 = nc;
      for (ic2 = 1; ic2 <= _e4; ++ic2) {
        ic = index_ic(ic2);
        args_cmpr(ic2, i_ref_temp) = ref_temp(ic);
        args_cmpr(ic2, i_q_cond) = q_cond(ic);
        args_cmpr(ic2, i_rho_dry) = rho_dry(ic);
        args_cmpr(ic2, i_rho_wet) = rho_wet(ic);
        args_cmpr(ic2, i_dt_over_lz) = dt_over_lz(ic);
      } }
      calc_cond_properties(nc, cond_params, &args_cmpr(args_cmpr.lb(1), i_ref_temp), &args_cmpr(args_cmpr.lb(1), i_q_cond), &args_cmpr(args_cmpr.lb(1), i_rho_dry), &args_cmpr(args_cmpr.lb(1), i_rho_wet), &args_cmpr(args_cmpr.lb(1), i_dt_over_lz), &args_cmpr(args_cmpr.lb(1), i_q_loc_cond), &args_cmpr(args_cmpr.lb(1), i_n_cond), &args_cmpr(args_cmpr.lb(1), i_r_cond), &args_cmpr(args_cmpr.lb(1), i_wf_cond), &args_cmpr(args_cmpr.lb(1), i_kq_cond), &args_cmpr(args_cmpr.lb(1), i_kt_cond));
      { const int _e5 = nc;
      for (ic2 = 1; ic2 <= _e5; ++ic2) {
        ic = index_ic(ic2);
        q_loc_cond(ic) = args_cmpr(ic2, i_q_loc_cond);
        n_cond(ic) = args_cmpr(ic2, i_n_cond);
        r_cond(ic) = args_cmpr(ic2, i_r_cond);
        wf_cond(ic) = args_cmpr(ic2, i_wf_cond);
        kq_cond(ic) = args_cmpr(ic2, i_kq_cond);
        kt_cond(ic) = args_cmpr(ic2, i_kt_cond);
      } }
      args_cmpr = decltype(args_cmpr)();
    }
  }
  return;
}

// calc_cond_properties (calc_cond_properties.f90 lines 41-188)
void calc_cond_properties(int n_points, cond_params_type& cond_params, float* ref_temp_p, float* q_cond_p, float* rho_dry_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* n_cond_p, float* r_cond_p, float* wf_cond_p, float* kq_cond_p, float* kt_cond_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::homnuc_temp;
  using comorph_constants_mod::solve_wf_tolerance;
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  V1<float> rho_wet{rho_wet_p, 1};
  V1<float> dt_over_lz{dt_over_lz_p, 1};
  V1<float> q_loc_cond{q_loc_cond_p, 1};
  V1<float> n_cond{n_cond_p, 1};
  V1<float> r_cond{r_cond_p, 1};
  V1<float> wf_cond{wf_cond_p, 1};
  V1<float> kq_cond{kq_cond_p, 1};
  V1<float> kt_cond{kt_cond_p, 1};
  [[maybe_unused]] A1<float> resid(1, n_points);
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    n_cond(ic) = cond_params.n;
  } }
  if ((std::abs(cond_params.fac_tdep_n) > zero)) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      n_cond(ic) = (n_cond(ic) * std::exp((cond_params.fac_tdep_n * ((fmax2(fmin2(ref_temp(ic), melt_temp), homnuc_temp) - melt_temp)))));
    } }
  }
  set_cond_radius(n_points, cond_params.r_min, cond_params.rho, ptr(q_cond), ptr(n_cond), ptr(r_cond));
  fall_speed(n_points, cond_params.area_coef, cond_params.rho, ptr(rho_wet), ptr(r_cond), ptr(wf_cond));
  fall_out(n_points, ptr(wf_cond), ptr(dt_over_lz), ptr(q_cond), ptr(q_loc_cond));
  set_cond_radius(n_points, cond_params.r_min, cond_params.rho, ptr(q_loc_cond), ptr(n_cond), ptr(r_cond));
  fall_speed(n_points, cond_params.area_coef, cond_params.rho, ptr(rho_wet), ptr(r_cond), ptr(resid));
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    resid(ic) = (resid(ic) - wf_cond(ic));
  } }
  nc = 0;
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    if ((std::abs(resid(ic)) > (solve_wf_tolerance * wf_cond(ic)))) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    solve_wf_cond(n_points, nc, ptr(index_ic), cond_params, ptr(q_cond), ptr(n_cond), ptr(rho_wet), ptr(dt_over_lz), ptr(q_loc_cond), ptr(r_cond), ptr(wf_cond), ptr(resid));
  }
  calc_kqkt(n_points, cond_params.area_coef, ptr(n_cond), ptr(r_cond), ptr(wf_cond), ptr(rho_dry), ptr(kq_cond), ptr(kt_cond));
  return;
}

}  // namespace lfric::physics::cm
