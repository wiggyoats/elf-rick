// solve_detrainment (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "physics/comorph/gen/solve_detrainment.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"
#include "physics/comorph/modules/comorph_constants_mod.hpp"
#include "physics/comorph/modules/solve_detrainment_mod.hpp"

namespace lfric::physics::cm {

// solve_detrainment (solve_detrainment.f90 lines 173-319)
void solve_detrainment(int n_points, int nc, int* index_ic_p, float* mean_buoy_p, float* core_buoy_p, float* power_p, float* delta_tv_sub_p, float* x_edge_p, float* frac_p) {
  using comorph_constants_mod::one;
  using solve_detrainment_mod::i_mean_buoy;
  using solve_detrainment_mod::i_core_buoy;
  using solve_detrainment_mod::i_power;
  using solve_detrainment_mod::i_delta_tv_sub;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> mean_buoy{mean_buoy_p, 1};
  V1<float> core_buoy{core_buoy_p, 1};
  V1<float> power{power_p, 1};
  V1<float> delta_tv_sub{delta_tv_sub_p, 1};
  V1<float> x_edge{x_edge_p, 1};
  V1<float> frac{frac_p, 1};
  const int n_real_sca = 0;
  const int n_real_arr = 4;
  [[maybe_unused]] A1<float> x_edge_a(1, nc);
  [[maybe_unused]] A1<float> resid_a(1, nc);
  [[maybe_unused]] A1<float> x_edge_b(1, nc);
  [[maybe_unused]] A1<float> resid_b(1, nc);
  [[maybe_unused]] A1<float> x_edge_cmpr(1, nc);
  [[maybe_unused]] A1<float> frac_cmpr(1, nc);
  [[maybe_unused]] A1<float> args_real_sca(1, n_real_sca);
  [[maybe_unused]] A2<float> args_real_arr(1, nc, 1, n_real_arr);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if ((nc == n_points)) {
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      args_real_arr(ic, i_mean_buoy) = mean_buoy(ic);
      args_real_arr(ic, i_core_buoy) = core_buoy(ic);
      args_real_arr(ic, i_power) = power(ic);
      args_real_arr(ic, i_delta_tv_sub) = delta_tv_sub(ic);
    } }
    solve_det_init_guesses(n_points, ptr(x_edge), ptr(frac), ptr(mean_buoy), ptr(core_buoy), ptr(power), ptr(delta_tv_sub), ptr(x_edge_a), ptr(resid_a), ptr(x_edge_b), ptr(resid_b));
    /* F2C-UNSUPPORTED (line 260): unknown routine brent_dekker_solve */
    throw std::runtime_error("solve_detrainment: line 260 not ported (unknown routine brent_dekker_solve)");
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      frac(ic) = frpow(x_edge(ic), ((power(ic) + one)));
    } }
  } else {
    throw std::runtime_error("solve_detrainment: lines 278-313 not ported (not run in the BOMEX reference)");
  }
  return;
}

// solve_det_init_guesses (solve_detrainment.f90 lines 324-429)
void solve_det_init_guesses(int n_points, float* x_edge_p, float* frac_p, float* mean_buoy_p, float* core_buoy_p, float* power_p, float* delta_tv_sub_p, float* x_edge_a_p, float* resid_a_p, float* x_edge_b_p, float* resid_b_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::two;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::min_delta;
  V1<float> x_edge{x_edge_p, 1};
  V1<float> frac{frac_p, 1};
  V1<float> mean_buoy{mean_buoy_p, 1};
  V1<float> core_buoy{core_buoy_p, 1};
  V1<float> power{power_p, 1};
  V1<float> delta_tv_sub{delta_tv_sub_p, 1};
  V1<float> x_edge_a{x_edge_a_p, 1};
  V1<float> resid_a{resid_a_p, 1};
  V1<float> x_edge_b{x_edge_b_p, 1};
  V1<float> resid_b{resid_b_p, 1};
  [[maybe_unused]] A1<float> pp1_over_pp2(1, n_points);
  [[maybe_unused]] float x_edge_2 = uninit_value<float>();
  [[maybe_unused]] float x_edge_3 = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    pp1_over_pp2(ic) = (((power(ic) + one)) / ((power(ic) + two)));
  } }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    x_edge_a(ic) = zero;
    resid_a(ic) = ((pp1_over_pp2(ic) * (core_buoy(ic))) / ((core_buoy(ic) - mean_buoy(ic))));
  } }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    x_edge_b(ic) = x_edge(ic);
    resid_b(ic) = (((pp1_over_pp2(ic) * ((core_buoy(ic) - (frac(ic) * delta_tv_sub(ic))))) / ((core_buoy(ic) - mean_buoy(ic)))) - x_edge(ic));
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    x_edge_2 = (((pp1_over_pp2(ic) * core_buoy(ic)) / ((core_buoy(ic) - mean_buoy(ic)))) + min_delta);
    x_edge_3 = frpow(((core_buoy(ic) / fmax2(delta_tv_sub(ic), sqrt_min_float))), ((one / ((power(ic) + one)))));
    if (((x_edge_2 < x_edge(ic)) && (x_edge_2 <= x_edge_3))) {
      x_edge_b(ic) = x_edge_2;
      resid_b(ic) = (((pp1_over_pp2(ic) * ((core_buoy(ic) - ((frpow(x_edge_2, ((power(ic) + one)))) * delta_tv_sub(ic))))) / ((core_buoy(ic) - mean_buoy(ic)))) - x_edge_2);
    } else if ((x_edge_3 < x_edge(ic))) {
      x_edge_b(ic) = x_edge_3;
      resid_b(ic) = (-x_edge_3);
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
