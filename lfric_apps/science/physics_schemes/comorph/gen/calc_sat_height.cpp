// calc_sat_height (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_sat_height.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"

namespace lfric::physics::cm {

// calc_sat_height (calc_sat_height.f90 lines 30-376)
void calc_sat_height(int n_points, int n_points_sublevs, lg l_mean_with_core, lg l_down, int j_buoy, float* prev_ss_p, float* next_ss_p, float* prev_tvl_p, float* next_tvl_p, int* i_next_p, int* i_sat_p, float* sublevs_p, int* i_core_sat_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  V1<float> prev_ss{prev_ss_p, 1};
  V1<float> next_ss{next_ss_p, 1};
  V1<float> prev_tvl{prev_tvl_p, 1};
  V1<float> next_tvl{next_tvl_p, 1};
  V1<int> i_next{i_next_p, 1};
  V1<int> i_sat{i_sat_p, 1};
  V3<float> sublevs{sublevs_p, 1, (n_points_sublevs), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_core_sat{i_core_sat_p, 1};
  [[maybe_unused]] int n_sat = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_sat(1, n_points);
  [[maybe_unused]] int n_new = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_new(1, n_points);
  [[maybe_unused]] A1<float> sat_height(1, n_points);
  [[maybe_unused]] A1<float> sat_par_virt_temp(1, n_points);
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  n_sat = 0;
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    if ((bool((prev_ss(ic) > zero)) != bool((next_ss(ic) > zero)))) {
      n_sat = (n_sat + 1);
      index_ic_sat(n_sat) = ic;
    }
  } }
  if ((n_sat > 0)) {
    { const int _e2 = n_sat;
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      ic = index_ic_sat(ic2);
      interp = (-(prev_ss(ic) / ((next_ss(ic) - prev_ss(ic)))));
      sat_height(ic) = ((((one - interp)) * sublevs(ic, j_height, i_prev)) + (interp * sublevs(ic, j_height, i_next(ic))));
      sat_par_virt_temp(ic) = ((((one - interp)) * prev_tvl(ic)) + (interp * next_tvl(ic)));
    } }
    if (l_down) {
      { const int _e3 = n_sat;
      for (ic2 = 1; ic2 <= _e3; ++ic2) {
        ic = index_ic_sat(ic2);
        sat_height(ic) = fmin2(fmax2(sat_height(ic), sublevs(ic, j_height, i_next(ic))), sublevs(ic, j_height, i_prev));
      } }
    } else {
      { const int _e4 = n_sat;
      for (ic2 = 1; ic2 <= _e4; ++ic2) {
        ic = index_ic_sat(ic2);
        sat_height(ic) = fmax2(fmin2(sat_height(ic), sublevs(ic, j_height, i_next(ic))), sublevs(ic, j_height, i_prev));
      } }
    }
    if ((l_mean_with_core && (i_core_sat_p != nullptr))) {
      { const int _e5 = n_sat;
      for (ic2 = 1; ic2 <= _e5; ++ic2) {
        ic = index_ic_sat(ic2);
        if ((i_core_sat(ic) > 0)) {
          if (l_down) {
            if ((next_ss(ic) > prev_ss(ic))) {
              throw std::runtime_error("calc_sat_height: lines 175-178 not ported (not run in the BOMEX reference)");
            } else {
              if ((sublevs(ic, j_height, i_core_sat(ic)) <= sat_height(ic))) {
                i_sat(ic) = i_core_sat(ic);
              }
            }
          } else {
            if ((next_ss(ic) > prev_ss(ic))) {
              if ((sublevs(ic, j_height, i_core_sat(ic)) <= sat_height(ic))) {
                i_sat(ic) = i_core_sat(ic);
              }
            } else {
              if ((sublevs(ic, j_height, i_core_sat(ic)) >= sat_height(ic))) {
                i_sat(ic) = i_core_sat(ic);
              }
            }
          }
          if ((i_sat(ic) == i_core_sat(ic))) {
            interp = (((sublevs(ic, j_height, i_core_sat(ic)) - sublevs(ic, j_height, i_prev))) / ((sublevs(ic, j_height, i_next(ic)) - sublevs(ic, j_height, i_prev))));
            sat_par_virt_temp(ic) = ((((one - interp)) * prev_tvl(ic)) + (interp * next_tvl(ic)));
            sat_height(ic) = sublevs(ic, j_height, i_core_sat(ic));
          }
        }
      } }
      n_new = 0;
      { const int _e6 = n_sat;
      for (ic2 = 1; ic2 <= _e6; ++ic2) {
        ic = index_ic_sat(ic2);
        if ((i_sat(ic) == 0)) {
          n_new = (n_new + 1);
          index_ic_new(n_new) = ic;
        }
      } }
    } else {
      n_new = n_sat;
      { const int _e7 = n_sat;
      for (ic2 = 1; ic2 <= _e7; ++ic2) {
        index_ic_new(ic2) = index_ic_sat(ic2);
      } }
    }
    if (l_down) {
      { const int _e8 = n_new;
      for (ic2 = 1; ic2 <= _e8; ++ic2) {
        ic = index_ic_new(ic2);
        i_sat(ic) = (i_prev + 1);
        if ((i_next(ic) > (i_prev + 1))) {
          { const int _e9 = (i_next(ic) - 1);
          for (i_lev = (i_prev + 1); i_lev <= _e9; ++i_lev) {
            if ((sat_height(ic) <= sublevs(ic, j_height, i_lev))) {
              i_sat(ic) = (i_lev + 1);
            }
          } }
        }
      } }
    } else {
      { const int _e10 = n_new;
      for (ic2 = 1; ic2 <= _e10; ++ic2) {
        ic = index_ic_new(ic2);
        i_sat(ic) = (i_prev + 1);
        if ((i_next(ic) > (i_prev + 1))) {
          { const int _e11 = (i_next(ic) - 1);
          for (i_lev = (i_prev + 1); i_lev <= _e11; ++i_lev) {
            if ((sat_height(ic) >= sublevs(ic, j_height, i_lev))) {
              i_sat(ic) = (i_lev + 1);
            }
          } }
        }
      } }
    }
    { const int _e12 = n_new;
    for (ic2 = 1; ic2 <= _e12; ++ic2) {
      ic = index_ic_new(ic2);
      { const int _e13 = i_sat(ic); const int _s14 = (-1);
      for (i_lev = i_next(ic); _s14 > 0 ? i_lev <= _e13 : i_lev >= _e13; i_lev += _s14) {
        { const int _e15 = n_sublev_vars;
        for (i_field = 1; i_field <= _e15; ++i_field) {
          sublevs(ic, i_field, (i_lev + 1)) = sublevs(ic, i_field, i_lev);
        } }
      } }
      i_next(ic) = (i_next(ic) + 1);
      interp = (((sat_height(ic) - sublevs(ic, j_height, i_prev))) / ((sublevs(ic, j_height, i_next(ic)) - sublevs(ic, j_height, i_prev))));
      { const int _e16 = (j_mean_buoy - 1);
      for (i_field = (j_height + 1); i_field <= _e16; ++i_field) {
        sublevs(ic, i_field, i_sat(ic)) = ((((one - interp)) * sublevs(ic, i_field, i_prev)) + (interp * sublevs(ic, i_field, i_next(ic))));
      } }
      sublevs(ic, j_height, i_sat(ic)) = sat_height(ic);
    } }
    if ((l_mean_with_core && (i_core_sat_p != nullptr))) {
      { const int _e17 = n_new;
      for (ic2 = 1; ic2 <= _e17; ++ic2) {
        ic = index_ic_new(ic2);
        if ((i_core_sat(ic) >= i_sat(ic))) i_core_sat(ic) = (i_core_sat(ic) + 1);
      } }
    }
    { const int _e18 = n_sat;
    for (ic2 = 1; ic2 <= _e18; ++ic2) {
      ic = index_ic_sat(ic2);
      sublevs(ic, j_buoy, i_sat(ic)) = (sat_par_virt_temp(ic) - sublevs(ic, j_env_tv, i_sat(ic)));
    } }
  }
  if ((l_mean_with_core && (i_core_sat_p != nullptr))) {
    n_sat = 0;
    { const int _e19 = n_points;
    for (ic = 1; ic <= _e19; ++ic) {
      if (((i_core_sat(ic) > 0) && ((!(i_sat(ic) == i_core_sat(ic)))))) {
        n_sat = (n_sat + 1);
        index_ic_sat(n_sat) = ic;
      }
    } }
    if ((n_sat > 0)) {
      { const int _e20 = n_sat;
      for (ic2 = 1; ic2 <= _e20; ++ic2) {
        ic = index_ic_sat(ic2);
        interp = (((sublevs(ic, j_height, i_core_sat(ic)) - sublevs(ic, j_height, (i_core_sat(ic) - 1)))) / ((sublevs(ic, j_height, (i_core_sat(ic) + 1)) - sublevs(ic, j_height, (i_core_sat(ic) - 1)))));
        sublevs(ic, j_mean_buoy, i_core_sat(ic)) = ((((one - interp)) * sublevs(ic, j_mean_buoy, (i_core_sat(ic) - 1))) + (interp * sublevs(ic, j_mean_buoy, (i_core_sat(ic) + 1))));
      } }
    }
    n_sat = 0;
    { const int _e21 = n_points;
    for (ic = 1; ic <= _e21; ++ic) {
      if (((i_sat(ic) > 0) && ((!(i_sat(ic) == i_core_sat(ic)))))) {
        n_sat = (n_sat + 1);
        index_ic_sat(n_sat) = ic;
      }
    } }
    if ((n_sat > 0)) {
      { const int _e22 = n_sat;
      for (ic2 = 1; ic2 <= _e22; ++ic2) {
        ic = index_ic_sat(ic2);
        interp = (((sublevs(ic, j_height, i_sat(ic)) - sublevs(ic, j_height, (i_sat(ic) - 1)))) / ((sublevs(ic, j_height, (i_sat(ic) + 1)) - sublevs(ic, j_height, (i_sat(ic) - 1)))));
        sublevs(ic, j_core_buoy, i_sat(ic)) = ((((one - interp)) * sublevs(ic, j_core_buoy, (i_sat(ic) - 1))) + (interp * sublevs(ic, j_core_buoy, (i_sat(ic) + 1))));
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
