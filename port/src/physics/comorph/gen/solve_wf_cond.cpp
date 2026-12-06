// solve_wf_cond (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "physics/comorph/gen/solve_wf_cond.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"
#include "physics/comorph/modules/comorph_constants_mod.hpp"
#include "physics/comorph/modules/solve_wf_cond_mod.hpp"
#include "physics/comorph/gen/fall_out.hpp"
#include "physics/comorph/gen/set_cond_radius.hpp"

namespace lfric::physics::cm {

// solve_wf_cond (solve_wf_cond.f90 lines 132-326)
void solve_wf_cond(int n_points, int nc, int* index_ic_p, cond_params_type& cond_params, float* q_cond_p, float* n_cond_p, float* rho_wet_p, float* dt_over_lz_p, float* q_loc_cond_p, float* r_cond_p, float* wf_cond_p, float* resid_p) {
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
    /* F2C-UNSUPPORTED (line 250): unknown routine brent_dekker_solve */
    throw std::runtime_error("solve_wf_cond: line 250 not ported (unknown routine brent_dekker_solve)");
    fall_out(n_points, ptr(wf_cond), ptr(dt_over_lz), ptr(q_cond), ptr(q_loc_cond));
    set_cond_radius(n_points, cond_params.r_min, cond_params.rho, ptr(q_loc_cond), ptr(n_cond), ptr(r_cond));
  } else {
    throw std::runtime_error("solve_wf_cond: lines 270-320 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::cm
