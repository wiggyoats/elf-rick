// init_sublevs (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/init_sublevs.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/env_half_mod.hpp"

namespace lfric::physics::cm {

// init_sublevs (init_sublevs.f90 lines 29-228)
void init_sublevs(int n_points, int n_points_super, lg l_down, float* prev_height_p, float* next_height_p, float* env_prev_super_p, float* env_next_super_p, float* par_mean_virt_temp_p, float* par_core_virt_temp_p, float* par_mean_wind_w_p, float* par_core_wind_w_p, float* par_prev_super_p, float* par_conv_super_p, float* delta_tv_p, float* sum_massflux_det_p, float* sublevs_p, int* i_next_p, int* i_sat_p, int* i_core_sat_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::l_par_core;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::alpha_detrain;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_massflux_d;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_delta_tv;
  using sublevs_mod::j_env_w;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  using sublevs_mod::j_mean_wex;
  using sublevs_mod::j_core_wex;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_massflux_d;
  using env_half_mod::n_env_half;
  using env_half_mod::i_virt_temp;
  using env_half_mod::i_wind_w_half;
  V1<float> prev_height{prev_height_p, 1};
  V1<float> next_height{next_height_p, 1};
  V2<float> env_prev_super{env_prev_super_p, 1, (n_points_super), 1, (n_env_half)};
  V2<float> env_next_super{env_next_super_p, 1, (n_points_super), 1, (n_env_half)};
  V1<float> par_mean_virt_temp{par_mean_virt_temp_p, 1};
  V1<float> par_core_virt_temp{par_core_virt_temp_p, 1};
  V1<float> par_mean_wind_w{par_mean_wind_w_p, 1};
  V1<float> par_core_wind_w{par_core_wind_w_p, 1};
  V2<float> par_prev_super{par_prev_super_p, 1, (n_points), 1, (n_par)};
  V2<float> par_conv_super{par_conv_super_p, 1, (n_points_super), 1, (n_par)};
  V1<float> delta_tv{delta_tv_p, 1};
  V1<float> sum_massflux_det{sum_massflux_det_p, 1};
  V3<float> sublevs{sublevs_p, 1, (n_points), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V1<int> i_sat{i_sat_p, 1};
  V1<int> i_core_sat{i_core_sat_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i_next(ic) = (i_prev + 1);
    i_sat(ic) = 0;
    i_core_sat(ic) = 0;
    sublevs(ic, j_height, i_prev) = prev_height(ic);
    sublevs(ic, j_height, i_next(ic)) = next_height(ic);
    sublevs(ic, j_massflux_d, i_prev) = par_prev_super(ic, i_massflux_d);
    sublevs(ic, j_massflux_d, i_next(ic)) = par_conv_super(ic, i_massflux_d);
    sublevs(ic, j_env_tv, i_prev) = env_prev_super(ic, i_virt_temp);
    sublevs(ic, j_env_tv, i_next(ic)) = env_next_super(ic, i_virt_temp);
    sublevs(ic, j_env_w, i_prev) = env_prev_super(ic, i_wind_w_half);
    sublevs(ic, j_env_w, i_next(ic)) = env_next_super(ic, i_wind_w_half);
    sublevs(ic, j_mean_buoy, i_prev) = (par_mean_virt_temp(ic) - env_prev_super(ic, i_virt_temp));
    sublevs(ic, j_mean_wex, i_prev) = (par_mean_wind_w(ic) - env_prev_super(ic, i_wind_w_half));
    sublevs(ic, j_mean_buoy, i_next(ic)) = zero;
    sublevs(ic, j_mean_wex, i_next(ic)) = zero;
  } }
  if (l_par_core) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      sublevs(ic, j_core_buoy, i_prev) = (par_core_virt_temp(ic) - env_prev_super(ic, i_virt_temp));
      sublevs(ic, j_core_wex, i_prev) = (par_core_wind_w(ic) - env_prev_super(ic, i_wind_w_half));
      sublevs(ic, j_core_buoy, i_next(ic)) = zero;
      sublevs(ic, j_core_wex, i_next(ic)) = zero;
    } }
  }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    sublevs(ic, j_delta_tv, i_next(ic)) = ((((delta_tv(ic) * comorph_timestep) * sum_massflux_det(ic)) * ((par_conv_super(ic, i_massflux_d) / fmax2(par_prev_super(ic, i_massflux_d), min_float)))) * alpha_detrain);
  } }
  if (l_down) {
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      sublevs(ic, j_delta_tv, i_next(ic)) = fmin2(sublevs(ic, j_delta_tv, i_next(ic)), zero);
    } }
  } else {
    { const int _e5 = n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      sublevs(ic, j_delta_tv, i_next(ic)) = fmax2(sublevs(ic, j_delta_tv, i_next(ic)), zero);
    } }
  }
  { const int _e6 = n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    sublevs(ic, j_delta_tv, i_prev) = sublevs(ic, j_delta_tv, i_next(ic));
  } }
  { const int _e7 = max_sublevs;
  for (i_lev = (i_prev + 2); i_lev <= _e7; ++i_lev) {
    { const int _e8 = n_sublev_vars;
    for (i_field = 1; i_field <= _e8; ++i_field) {
      { const int _e9 = n_points;
      for (ic = 1; ic <= _e9; ++ic) {
        sublevs(ic, i_field, i_lev) = zero;
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
