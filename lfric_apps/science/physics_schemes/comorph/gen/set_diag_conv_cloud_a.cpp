// set_diag_conv_cloud_a (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_diag_conv_cloud_a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_rho_dry.hpp"
#include "science/physics_schemes/comorph/gen/interp_diag_conv_cloud_a.hpp"

namespace lfric::physics::cm {

// set_diag_conv_cloud_a (set_diag_conv_cloud_a.f90 lines 30-333)
void set_diag_conv_cloud_a(int n_points, int n_points_env, int n_points_res, int n_points_prev, int n_points_next, int n_fields_tot, float* grid_prev_p, float* grid_next_p, float* frac_level_step_p, float* prev_virt_temp_p, float* next_virt_temp_p, float* prev_massflux_d_p, float* next_massflux_d_p, float* prev_radius_p, float* next_radius_p, float* par_prev_mean_p, float* par_next_mean_p, float* sublevs_p, int* i_next_p, int* i_sat_p, float* convcloud_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::half;
  using comorph_constants_mod::gravity;
  using comorph_constants_mod::cf_conv_fac;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::i_sg_frac_liq;
  using comorph_constants_mod::i_sg_frac_ice;
  using comorph_constants_mod::wind_w_buoy_fac;
  using comorph_constants_mod::w_min;
  using comorph_constants_mod::l_cv_cloudfrac;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_cf_liq;
  using cloudfracs_type_mod::n_convcloud;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_mean_buoy;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  V2<float> grid_prev{grid_prev_p, 1, (n_points_env), 1, (n_grid)};
  V2<float> grid_next{grid_next_p, 1, (n_points_env), 1, (n_grid)};
  V1<float> frac_level_step{frac_level_step_p, 1};
  V1<float> prev_virt_temp{prev_virt_temp_p, 1};
  V1<float> next_virt_temp{next_virt_temp_p, 1};
  V1<float> prev_massflux_d{prev_massflux_d_p, 1};
  V1<float> next_massflux_d{next_massflux_d_p, 1};
  V1<float> prev_radius{prev_radius_p, 1};
  V1<float> next_radius{next_radius_p, 1};
  V2<float> par_prev_mean{par_prev_mean_p, 1, (n_points_prev), i_temperature, (n_fields) - (i_temperature) + 1};
  V2<float> par_next_mean{par_next_mean_p, 1, (n_points_next), 1, (n_fields_tot)};
  V3<float> sublevs{sublevs_p, 1, (n_points), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V1<int> i_sat{i_sat_p, 1};
  V2<float> convcloud_super{convcloud_super_p, 1, (n_points_res), 1, (n_convcloud)};
  [[maybe_unused]] A1<float> rho_dry(1, n_points);
  [[maybe_unused]] A1<float> mean_buoy(1, n_points);
  [[maybe_unused]] A1<float> prev_cf_conv(1, n_points);
  [[maybe_unused]] A1<float> next_cf_conv(1, n_points);
  [[maybe_unused]] A1<float> prev_q_cl_conv(1, n_points);
  [[maybe_unused]] A1<float> next_q_cl_conv(1, n_points);
  [[maybe_unused]] A1<float> prev_q_cf_conv(1, n_points);
  [[maybe_unused]] A1<float> next_q_cf_conv(1, n_points);
  [[maybe_unused]] A2<float> par_prev_cloudfracs;
  [[maybe_unused]] A2<float> par_next_cloudfracs;
  [[maybe_unused]] A1<float> sat_height(1, n_points);
  [[maybe_unused]] A2<float> convcloud_step(1, n_points, 1, n_convcloud);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    mean_buoy(ic) = zero;
  } }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    { const int _e3 = (i_next(ic) - 1);
    for (i_lev = i_prev; i_lev <= _e3; ++i_lev) {
      mean_buoy(ic) = (mean_buoy(ic) + ((half * ((sublevs(ic, j_mean_buoy, i_lev) + sublevs(ic, j_mean_buoy, (i_lev + 1))))) * ((sublevs(ic, j_height, (i_lev + 1)) - sublevs(ic, j_height, i_lev)))));
    } }
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    mean_buoy(ic) = (mean_buoy(ic) / ((sublevs(ic, i_height, i_next(ic)) - sublevs(ic, i_height, i_prev))));
  } }
  calc_rho_dry(n_points, &par_prev_mean(1, i_temperature), &par_prev_mean(1, i_q_vap), &grid_prev(1, i_pressure), ptr(rho_dry));
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    prev_cf_conv(ic) = (prev_massflux_d(ic) / (((rho_dry(ic) * wind_w_buoy_fac) * std::sqrt(fmax2(((((gravity / prev_virt_temp(ic))) * mean_buoy(ic)) * prev_radius(ic)), (w_min * w_min))))));
  } }
  calc_rho_dry(n_points, &par_next_mean(1, i_temperature), &par_next_mean(1, i_q_vap), &grid_next(1, i_pressure), ptr(rho_dry));
  { const int _e6 = n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    next_cf_conv(ic) = (next_massflux_d(ic) / (((rho_dry(ic) * wind_w_buoy_fac) * std::sqrt(fmax2(((((gravity / next_virt_temp(ic))) * mean_buoy(ic)) * next_radius(ic)), (w_min * w_min))))));
  } }
  { const int _e7 = n_points;
  for (ic = 1; ic <= _e7; ++ic) {
    prev_q_cl_conv(ic) = zero;
    prev_q_cf_conv(ic) = zero;
    next_q_cl_conv(ic) = zero;
    next_q_cf_conv(ic) = zero;
  } }
  { const int _e8 = n_cond_species;
  for (i_cond = 1; i_cond <= _e8; ++i_cond) {
    i_field = ((i_qc_first - 1) + i_cond);
    if ((cond_params(i_cond).pt->i_sg == i_sg_frac_liq)) {
      { const int _e9 = n_points;
      for (ic = 1; ic <= _e9; ++ic) {
        prev_q_cl_conv(ic) = (prev_q_cl_conv(ic) + par_prev_mean(ic, i_field));
        next_q_cl_conv(ic) = (next_q_cl_conv(ic) + par_next_mean(ic, i_field));
      } }
    }
    if ((cond_params(i_cond).pt->i_sg == i_sg_frac_ice)) {
      { const int _e10 = n_points;
      for (ic = 1; ic <= _e10; ++ic) {
        prev_q_cf_conv(ic) = (prev_q_cf_conv(ic) + par_prev_mean(ic, i_field));
        next_q_cf_conv(ic) = (next_q_cf_conv(ic) + par_next_mean(ic, i_field));
      } }
    }
  } }
  { const int _e11 = n_points;
  for (ic = 1; ic <= _e11; ++ic) {
    prev_q_cl_conv(ic) = (prev_q_cl_conv(ic) * prev_cf_conv(ic));
    prev_q_cf_conv(ic) = (prev_q_cf_conv(ic) * prev_cf_conv(ic));
    next_q_cl_conv(ic) = (next_q_cl_conv(ic) * next_cf_conv(ic));
    next_q_cf_conv(ic) = (next_q_cf_conv(ic) * next_cf_conv(ic));
  } }
  { const int _e12 = n_points;
  for (ic = 1; ic <= _e12; ++ic) {
    prev_cf_conv(ic) = (prev_cf_conv(ic) * cf_conv_fac);
    next_cf_conv(ic) = (next_cf_conv(ic) * cf_conv_fac);
  } }
  { const int _e13 = n_points;
  for (ic = 1; ic <= _e13; ++ic) {
    if ((i_sat(ic) > 0)) {
      sat_height(ic) = sublevs(ic, i_height, i_sat(ic));
    } else {
      sat_height(ic) = zero;
    }
  } }
  if (l_cv_cloudfrac) {
    interp_diag_conv_cloud_a(n_points, n_points, n_points_prev, n_points_next, &grid_prev(1, i_height), &grid_next(1, i_height), ptr(sat_height), ptr(prev_cf_conv), ptr(next_cf_conv), ptr(prev_q_cl_conv), ptr(next_q_cl_conv), ptr(prev_q_cf_conv), ptr(next_q_cf_conv), &par_prev_mean(1, i_cf_liq), &par_next_mean(1, i_cf_liq), ptr(convcloud_step));
  } else {
    throw std::runtime_error("set_diag_conv_cloud_a: lines 290-314 not ported (not run in the BOMEX reference)");
  }
  { const int _e14 = n_convcloud;
  for (i_field = 1; i_field <= _e14; ++i_field) {
    { const int _e15 = n_points;
    for (ic = 1; ic <= _e15; ++ic) {
      convcloud_super(ic, i_field) = (convcloud_super(ic, i_field) + (convcloud_step(ic, i_field) * frac_level_step(ic)));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
