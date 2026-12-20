// set_det (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_det.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"
#include "science/physics_schemes/comorph/gen/solve_detrainment.hpp"
#include "science/physics_schemes/comorph/gen/wind_w_eqn.hpp"

namespace lfric::physics::cm {

// set_det (set_det.f90 lines 33-942)
void set_det(int n_points, int max_points, int n_points_res, int n_fields_tot, lg l_down, lg l_last_level, lg l_to_full_level, cmpr_type& cmpr, int k, std::string draft_string, float* sublevs_p, int* i_next_p, int& i_next_max, float* core_mean_ratio_p, float* par_mean_w_drag_p, float* par_core_w_drag_p, float* res_source_fields_p, float* par_next_mean_fields_p, float* par_next_core_fields_p, float* par_prev_super_p, float* par_conv_super_p, float* det_mass_d_p, float* det_fields_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::two;
  using comorph_constants_mod::half;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using comorph_constants_mod::l_par_core;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::sqrt_min_delta;
  using fields_type_mod::field_positive;
  using fields_type_mod::field_names;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::field_min_cons;
  using fields_type_mod::field_max_cons;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  using sublevs_mod::j_delta_tv;
  using sublevs_mod::j_massflux_d;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_env_w;
  using sublevs_mod::j_mean_wex;
  using sublevs_mod::j_core_wex;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_massflux_d;
  using parcel_type_mod::par_min;
  using parcel_type_mod::par_max;
  V3<float> sublevs{sublevs_p, 1, (n_points), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V1<float> core_mean_ratio{core_mean_ratio_p, 1};
  V1<float> par_mean_w_drag{par_mean_w_drag_p, 1};
  V1<float> par_core_w_drag{par_core_w_drag_p, 1};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res), 1, (n_fields_tot)};
  V2<float> par_next_mean_fields{par_next_mean_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> par_next_core_fields{par_next_core_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> par_prev_super{par_prev_super_p, 1, (n_points), 1, (n_par)};
  V2<float> par_conv_super{par_conv_super_p, 1, (max_points), 1, (n_par)};
  V1<float> det_mass_d{det_mass_d_p, 1};
  V2<float> det_fields{det_fields_p, 1, (n_points), 1, (n_fields_tot)};
  const float safety_thresh = (10.0f * min_delta);
  const std::string routinename = "SET_DET";
  [[maybe_unused]] float massflux_1 = uninit_value<float>();
  [[maybe_unused]] float massflux_2 = uninit_value<float>();
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] A1<float> frac(1, n_points);
  [[maybe_unused]] A1<float> x_edge(1, n_points);
  [[maybe_unused]] A1<float> power(1, n_points);
  [[maybe_unused]] A2<float> frac_sublevs(1, n_points, 1, max_sublevs);
  [[maybe_unused]] A2<float> x_edge_sublevs(1, n_points, 1, max_sublevs);
  [[maybe_unused]] A1<float> mean_buoydz(1, n_points);
  [[maybe_unused]] A1<float> core_buoydz(1, n_points);
  [[maybe_unused]] A1<float> q_tot(1, n_points);
  [[maybe_unused]] A1<float> chi_m1(1, n_points);
  [[maybe_unused]] A1<float> core_m_mean(1, n_points);
  [[maybe_unused]] float x_edge_new = uninit_value<float>();
  [[maybe_unused]] float wind_w_inc = uninit_value<float>();
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  std::string where_string;
  std::string field_name;
  [[maybe_unused]] float tolerance = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string((std::string("On input to set_det call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; "))) + std::string("par_next_mean_fields"));
    { const int _e1 = n_fields_tot;
    for (i_field = 1; i_field <= _e1; ++i_field) {
      check_bad_values_cmpr(cmpr, k, &par_next_mean_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), &field_min_cons(i_field), &field_max_cons(i_field), nullptr);
    } }
  }
  if (l_par_core) {
    if ((i_check_bad_values_cmpr > i_check_bad_none)) {
      where_string = (std::string((std::string((std::string("On input to set_det call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; "))) + std::string("par_next_core_fields"));
      { const int _e2 = n_fields_tot;
      for (i_field = 1; i_field <= _e2; ++i_field) {
        check_bad_values_cmpr(cmpr, k, &par_next_core_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), &field_min_cons(i_field), &field_max_cons(i_field), nullptr);
      } }
      where_string = (std::string("On input to set_det call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))));
      field_name = "core_mean_ratio";
      check_bad_values_cmpr(cmpr, k, ptr(core_mean_ratio), std::string(where_string), std::string(field_name), cm_tmp(zero), nullptr, nullptr);
    }
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      power(ic) = (core_mean_ratio(ic) - two);
      frac(ic) = one;
      x_edge(ic) = one;
      frac_sublevs(ic, i_prev) = one;
      x_edge_sublevs(ic, i_prev) = one;
    } }
    if (l_down) {
      { const int _e4 = i_next_max;
      for (i_lev = 1; i_lev <= _e4; ++i_lev) {
        { const int _e5 = n_points;
        for (ic = 1; ic <= _e5; ++ic) {
          sublevs(ic, j_mean_buoy, i_lev) = (-sublevs(ic, j_mean_buoy, i_lev));
          sublevs(ic, j_core_buoy, i_lev) = (-sublevs(ic, j_core_buoy, i_lev));
          sublevs(ic, j_delta_tv, i_lev) = (-sublevs(ic, j_delta_tv, i_lev));
        } }
      } }
    }
    { const int _e6 = (i_prev + 1); const int _s7 = (-1);
    for (i_lev = i_next_max; _s7 > 0 ? i_lev <= _e6 : i_lev >= _e6; i_lev += _s7) {
      nc = 0;
      { const int _e8 = n_points;
      for (ic = 1; ic <= _e8; ++ic) {
        if (((i_lev <= i_next(ic)) && (frac(ic) > zero))) {
          if ((sublevs(ic, j_mean_buoy, i_lev) >= (sublevs(ic, j_core_buoy, i_lev) * ((one - sqrt_min_delta))))) {
            if ((sublevs(ic, j_mean_buoy, i_lev) <= zero)) {
              x_edge(ic) = zero;
              frac(ic) = zero;
            } else if (((sublevs(ic, j_mean_buoy, i_lev) - (frac(ic) * sublevs(ic, j_delta_tv, i_lev))) <= zero)) {
              frac(ic) = (sublevs(ic, j_mean_buoy, i_lev) / sublevs(ic, j_delta_tv, i_lev));
              x_edge(ic) = frpow(frac(ic), ((one / ((power(ic) + one)))));
            }
          } else {
            if ((sublevs(ic, j_core_buoy, i_lev) <= zero)) {
              x_edge(ic) = zero;
              frac(ic) = zero;
            } else if ((sublevs(ic, j_delta_tv, i_lev) <= (safety_thresh * sublevs(ic, j_core_buoy, i_lev)))) {
              x_edge_new = ((((((power(ic) + one)) / ((power(ic) + two)))) * sublevs(ic, j_core_buoy, i_lev)) / ((sublevs(ic, j_core_buoy, i_lev) - sublevs(ic, j_mean_buoy, i_lev))));
              if ((x_edge_new < x_edge(ic))) {
                x_edge(ic) = x_edge_new;
                frac(ic) = frpow(x_edge_new, ((power(ic) + one)));
              }
            } else if ((((sublevs(ic, j_core_buoy, i_lev) - ((((((power(ic) + two)) / ((power(ic) + one)))) * ((sublevs(ic, j_core_buoy, i_lev) - sublevs(ic, j_mean_buoy, i_lev)))) * x_edge(ic))) - (frac(ic) * sublevs(ic, j_delta_tv, i_lev))) < (-(safety_thresh * sublevs(ic, j_core_buoy, i_lev))))) {
              nc = (nc + 1);
              index_ic(nc) = ic;
            }
          }
        }
      } }
      if ((nc > 0)) {
        solve_detrainment(n_points, nc, ptr(index_ic), &sublevs(1, j_mean_buoy, i_lev), &sublevs(1, j_core_buoy, i_lev), ptr(power), &sublevs(1, j_delta_tv, i_lev), ptr(x_edge), ptr(frac));
      }
      { const int _e9 = n_points;
      for (ic = 1; ic <= _e9; ++ic) {
        if (((frac(ic) < min_delta) || ((frac(ic) * par_conv_super(ic, i_massflux_d)) < min_float))) {
          x_edge(ic) = zero;
          frac(ic) = zero;
        }
        frac_sublevs(ic, i_lev) = frac(ic);
        x_edge_sublevs(ic, i_lev) = x_edge(ic);
      } }
    } }
    if (l_down) {
      { const int _e10 = i_next_max;
      for (i_lev = 1; i_lev <= _e10; ++i_lev) {
        { const int _e11 = n_points;
        for (ic = 1; ic <= _e11; ++ic) {
          sublevs(ic, j_mean_buoy, i_lev) = (-sublevs(ic, j_mean_buoy, i_lev));
          sublevs(ic, j_core_buoy, i_lev) = (-sublevs(ic, j_core_buoy, i_lev));
          sublevs(ic, j_delta_tv, i_lev) = (-sublevs(ic, j_delta_tv, i_lev));
        } }
      } }
    }
    if ((i_check_bad_values_cmpr > i_check_bad_none)) {
      where_string = (std::string("set_det call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))));
      field_name = "x_edge";
      check_bad_values_cmpr(cmpr, k, ptr(x_edge), std::string(where_string), std::string(field_name), cm_tmp(zero), cm_tmp(one), nullptr);
      field_name = "frac (non-detrained fraction)";
      check_bad_values_cmpr(cmpr, k, ptr(frac), std::string(where_string), std::string(field_name), cm_tmp(zero), cm_tmp(one), nullptr);
    }
    { const int _e12 = i_next_max;
    for (i_lev = (i_prev + 1); i_lev <= _e12; ++i_lev) {
      { const int _e13 = n_points;
      for (ic = 1; ic <= _e13; ++ic) {
        sublevs(ic, j_massflux_d, i_lev) = (sublevs(ic, j_massflux_d, i_lev) * frac_sublevs(ic, i_lev));
        sublevs(ic, j_delta_tv, i_lev) = (sublevs(ic, j_delta_tv, i_lev) * frac_sublevs(ic, i_lev));
      } }
    } }
    { const int _e14 = n_points;
    for (ic = 1; ic <= _e14; ++ic) {
      mean_buoydz(ic) = zero;
      core_buoydz(ic) = zero;
    } }
    { const int _e15 = i_next_max;
    for (i_lev = (i_prev + 1); i_lev <= _e15; ++i_lev) {
      wind_w_eqn(n_points, &sublevs(1, j_height, i_prev), &sublevs(1, j_height, (i_lev - 1)), &sublevs(1, j_height, i_lev), &sublevs(1, j_mean_buoy, (i_lev - 1)), &sublevs(1, j_mean_buoy, i_lev), &sublevs(1, j_delta_tv, (i_lev - 1)), &sublevs(1, j_delta_tv, i_lev), &sublevs(1, j_env_tv, (i_lev - 1)), &sublevs(1, j_env_tv, i_lev), ptr(par_mean_w_drag), ptr(mean_buoydz), &sublevs(1, j_mean_wex, i_lev));
      wind_w_eqn(n_points, &sublevs(1, j_height, i_prev), &sublevs(1, j_height, (i_lev - 1)), &sublevs(1, j_height, i_lev), &sublevs(1, j_core_buoy, (i_lev - 1)), &sublevs(1, j_core_buoy, i_lev), &sublevs(1, j_delta_tv, (i_lev - 1)), &sublevs(1, j_delta_tv, i_lev), &sublevs(1, j_env_tv, (i_lev - 1)), &sublevs(1, j_env_tv, i_lev), ptr(par_core_w_drag), ptr(core_buoydz), &sublevs(1, j_core_wex, i_lev));
    } }
    { const int _e16 = n_points;
    for (ic = 1; ic <= _e16; ++ic) {
      q_tot(ic) = zero;
    } }
    { const int _e17 = i_qc_last;
    for (i_field = i_qc_first; i_field <= _e17; ++i_field) {
      { const int _e18 = n_points;
      for (ic = 1; ic <= _e18; ++ic) {
        q_tot(ic) = (q_tot(ic) + par_next_mean_fields(ic, i_field));
      } }
    } }
    { const int _e19 = n_points;
    for (ic = 1; ic <= _e19; ++ic) {
      wind_w_inc = par_next_mean_fields(ic, i_wind_w);
      par_next_mean_fields(ic, i_wind_w) = (((sublevs(ic, j_env_w, i_next(ic)) + sublevs(ic, j_mean_wex, i_next(ic)))) * ((one + q_tot(ic))));
      par_next_core_fields(ic, i_wind_w) = (((sublevs(ic, j_env_w, i_next(ic)) + sublevs(ic, j_core_wex, i_next(ic)))) * ((one + q_tot(ic))));
      wind_w_inc = (par_next_mean_fields(ic, i_wind_w) - wind_w_inc);
      res_source_fields(ic, i_wind_w) = (res_source_fields(ic, i_wind_w) - (wind_w_inc * par_conv_super(ic, i_massflux_d)));
    } }
    { const int _e20 = n_points;
    for (ic = 1; ic <= _e20; ++ic) {
      { const int _e21 = i_next(ic);
      for (i_lev = (i_prev + 1); i_lev <= _e21; ++i_lev) {
        sublevs(ic, j_mean_wex, i_lev) = (sublevs(ic, j_mean_wex, i_lev) + (((one - x_edge_sublevs(ic, i_lev))) * ((sublevs(ic, j_core_wex, i_lev) - sublevs(ic, j_mean_wex, i_lev)))));
      } }
    } }
    { const int _e22 = n_points;
    for (ic = 1; ic <= _e22; ++ic) {
      if (((one - fmax2(x_edge(ic), frac(ic))) < sqrt_min_delta)) {
        chi_m1(ic) = (((one / ((power(ic) + one)))) * ((one - ((half * ((power(ic) + two))) * ((one - x_edge(ic)))))));
      } else {
        chi_m1(ic) = ((frac(ic) * ((one - x_edge(ic)))) / ((one - frac(ic))));
      }
    } }
    { const int _e23 = n_fields_tot;
    for (i_field = 1; i_field <= _e23; ++i_field) {
      { const int _e24 = n_points;
      for (ic = 1; ic <= _e24; ++ic) {
        core_m_mean(ic) = ((par_next_core_fields(ic, i_field) - par_next_mean_fields(ic, i_field)));
      } }
      if (field_positive(i_field)) {
        { const int _e25 = n_points;
        for (ic = 1; ic <= _e25; ++ic) {
          tolerance = safety_thresh;
          if (((par_next_mean_fields(ic, i_field) < min_float) && (par_next_mean_fields(ic, i_field) > zero))) {
            tolerance = fmin2((tolerance * ((min_float / par_next_mean_fields(ic, i_field)))), one);
          }
          core_m_mean(ic) = fmin2(core_m_mean(ic), ((par_next_mean_fields(ic, i_field) * ((power(ic) + one))) * ((one - tolerance))));
        } }
      }
      { const int _e26 = n_points;
      for (ic = 1; ic <= _e26; ++ic) {
        det_fields(ic, i_field) = (par_next_mean_fields(ic, i_field) - (chi_m1(ic) * core_m_mean(ic)));
      } }
      { const int _e27 = n_points;
      for (ic = 1; ic <= _e27; ++ic) {
        par_next_mean_fields(ic, i_field) = (par_next_mean_fields(ic, i_field) + (((one - x_edge(ic))) * core_m_mean(ic)));
      } }
    } }
  } else {
    { const int _e28 = n_fields_tot;
    for (i_field = 1; i_field <= _e28; ++i_field) {
      { const int _e29 = n_points;
      for (ic = 1; ic <= _e29; ++ic) {
        det_fields(ic, i_field) = par_next_mean_fields(ic, i_field);
      } }
    } }
    { const int _e30 = n_points;
    for (ic = 1; ic <= _e30; ++ic) {
      frac(ic) = one;
    } }
    { const int _e31 = i_next_max;
    for (i_lev = 2; i_lev <= _e31; ++i_lev) {
      { const int _e32 = n_points;
      for (ic = 1; ic <= _e32; ++ic) {
        if ((i_lev <= i_next(ic))) {
          if (((((sublevs(ic, j_mean_buoy, (i_lev - 1)) <= zero) && ((!l_down)))) || (((sublevs(ic, j_mean_buoy, (i_lev - 1)) >= zero) && l_down)))) {
            frac(ic) = zero;
          } else {
            interp = (((sublevs(ic, j_height, (i_lev - 1)) - sublevs(ic, j_height, i_prev))) / ((sublevs(ic, j_height, i_next(ic)) - sublevs(ic, j_height, i_prev))));
            massflux_1 = ((((one - interp)) * par_prev_super(ic, i_massflux_d)) + (interp * par_conv_super(ic, i_massflux_d)));
            interp = (((sublevs(ic, j_height, i_lev) - sublevs(ic, j_height, i_prev))) / ((sublevs(ic, j_height, i_next(ic)) - sublevs(ic, j_height, i_prev))));
            massflux_2 = ((((one - interp)) * par_prev_super(ic, i_massflux_d)) + (interp * par_conv_super(ic, i_massflux_d)));
            frac(ic) = (frac(ic) * fmin2(one, fmax2(zero, (((massflux_1 / massflux_2)) * ((sublevs(ic, j_mean_buoy, i_lev) / sublevs(ic, j_mean_buoy, (i_lev - 1))))))));
          }
        }
      } }
    } }
  }
  { const int _e33 = n_points;
  for (ic = 1; ic <= _e33; ++ic) {
    det_mass_d(ic) = (((one - frac(ic))) * par_conv_super(ic, i_massflux_d));
  } }
  { const int _e34 = n_points;
  for (ic = 1; ic <= _e34; ++ic) {
    par_conv_super(ic, i_massflux_d) = (par_conv_super(ic, i_massflux_d) - det_mass_d(ic));
  } }
  if ((l_last_level && ((!l_to_full_level)))) {
    if (l_down) {
      { const int _e35 = n_points;
      for (ic = 1; ic <= _e35; ++ic) {
        if ((par_conv_super(ic, i_massflux_d) > zero)) {
          det_mass_d(ic) = (det_mass_d(ic) + par_conv_super(ic, i_massflux_d));
          par_conv_super(ic, i_massflux_d) = zero;
          { const int _e36 = n_fields_tot;
          for (i_field = 1; i_field <= _e36; ++i_field) {
            det_fields(ic, i_field) = ((((one - frac(ic))) * det_fields(ic, i_field)) + (frac(ic) * par_next_mean_fields(ic, i_field)));
          } }
        }
      } }
    } else {
      throw std::runtime_error("set_det: lines 883-894 not ported (not run in the BOMEX reference)");
    }
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string((std::string("On output from set_det call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; "))) + std::string("par_next_mean_fields"));
    { const int _e37 = n_fields_tot;
    for (i_field = 1; i_field <= _e37; ++i_field) {
      check_bad_values_cmpr(cmpr, k, &par_next_mean_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), &field_min_cons(i_field), &field_max_cons(i_field), nullptr);
    } }
    where_string = (std::string((std::string((std::string("On output from set_det call for ") + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))))) + std::string("; "))) + std::string("det_fields"));
    { const int _e38 = n_fields_tot;
    for (i_field = 1; i_field <= _e38; ++i_field) {
      check_bad_values_cmpr(cmpr, k, &det_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), &field_min_cons(i_field), &field_max_cons(i_field), nullptr);
    } }
    field_name = "det_mass_d";
    check_bad_values_cmpr(cmpr, k, ptr(det_mass_d), std::string(where_string), std::string(field_name), &par_min(i_massflux_d), &par_max(i_massflux_d), nullptr);
    field_name = "next_massflux_d";
    check_bad_values_cmpr(cmpr, k, &par_conv_super(1, i_massflux_d), std::string(where_string), std::string(field_name), &par_min(i_massflux_d), &par_max(i_massflux_d), nullptr);
  }
  return;
}

}  // namespace lfric::physics::cm
