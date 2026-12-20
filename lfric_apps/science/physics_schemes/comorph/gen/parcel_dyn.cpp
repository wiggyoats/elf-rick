// parcel_dyn (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/parcel_dyn.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_dyn_mod.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"
#include "science/physics_schemes/comorph/gen/calc_rho_dry.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/sat_adjust.hpp"
#include "science/physics_schemes/comorph/gen/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/gen/precip_res_source.hpp"
#include "science/physics_schemes/comorph/gen/moist_proc.hpp"
#include "science/physics_schemes/comorph/gen/set_par_cloudfrac.hpp"
#include "science/physics_schemes/comorph/gen/calc_mean_q_cl_with_core.hpp"
#include "science/physics_schemes/comorph/gen/calc_qvl_supersat.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/calc_sat_height.hpp"
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"
#include "science/physics_schemes/comorph/gen/momentum_eqn.hpp"

namespace lfric::physics::cm {

// parcel_dyn (parcel_dyn.f90 lines 48-796)
void parcel_dyn(int n_points, int n_points_prev, int n_points_next, int n_points_env, int n_points_res, int n_points_sublevs, int n_points_diag, int n_diags_super, int n_fields_tot, lg l_down, lg l_tracer, cmpr_type& cmpr, int k, std::string draft_string, int i_call, float* grid_prev_p, float* grid_next_p, lg* l_within_bl_p, float* layer_mass_step_p, float* sum_massflux_p, float* massflux_d_p, float* par_radius_p, float* env_k_fields_p, float* nsq_dry_p, float* par_prev_fields_p, float* par_next_fields_p, float* sublevs_p, int* i_next_p, int* i_sat_p, float* par_w_drag_p, float* prev_ss_p, float* next_ss_p, float* prev_tvl_p, float* next_tvl_p, float* res_source_fields_p, plume_model_diags_type* plume_model_diags_p, float* diags_super_p, int* i_core_sat_p, float* next_core_fields_p, float* core_mean_ratio_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using comorph_constants_mod::wind_w_fac;
  using comorph_constants_mod::l_par_core;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::l_tracer_scav;
  using comorph_constants_mod::par_vert_len_fac;
  using comorph_constants_mod::i_mean_q_cl;
  using comorph_constants_mod::i_mean_q_cl_hom;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_cf_liq;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::n_fields;
  using fields_type_mod::field_names;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_mean_wex;
  using sublevs_mod::j_core_wex;
  using parcel_dyn_mod::i_call_genesis;
  using parcel_dyn_mod::i_call_mean;
  using parcel_dyn_mod::i_call_core;
  using parcel_dyn_mod::i_call_det;
  V2<float> grid_prev{grid_prev_p, 1, (n_points_env), 1, (n_grid)};
  V2<float> grid_next{grid_next_p, 1, (n_points_env), 1, (n_grid)};
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<float> layer_mass_step{layer_mass_step_p, 1};
  V1<float> sum_massflux{sum_massflux_p, 1};
  V1<float> massflux_d{massflux_d_p, 1};
  V1<float> par_radius{par_radius_p, 1};
  V2<float> env_k_fields{env_k_fields_p, 1, (n_points_env), 1, (n_fields)};
  V1<float> nsq_dry{nsq_dry_p, 1};
  V2<float> par_prev_fields{par_prev_fields_p, 1, (n_points_prev), i_temperature, (n_fields) - (i_temperature) + 1};
  V2<float> par_next_fields{par_next_fields_p, 1, (n_points_next), 1, (n_fields_tot)};
  V3<float> sublevs{sublevs_p, 1, (n_points_sublevs), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<int> i_next{i_next_p, 1};
  V1<int> i_sat{i_sat_p, 1};
  V1<float> par_w_drag{par_w_drag_p, 1};
  V1<float> prev_ss{prev_ss_p, 1};
  V1<float> next_ss{next_ss_p, 1};
  V1<float> prev_tvl{prev_tvl_p, 1};
  V1<float> next_tvl{next_tvl_p, 1};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res), 1, (n_fields_tot)};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags_super)};
  V1<int> i_core_sat{i_core_sat_p, 1};
  V2<float> next_core_fields{next_core_fields_p, 1, (n_points_next), 1, (n_fields_tot)};
  V1<float> core_mean_ratio{core_mean_ratio_p, 1};
  const lg l_update_q_false = false;
  const std::string routinename = "PARCEL_DYN";
  std::string call_string;
  [[maybe_unused]] A1<float> rho_dry(1, n_points);
  [[maybe_unused]] A1<float> delta_z(1, n_points);
  [[maybe_unused]] A1<float> delta_t(1, n_points);
  [[maybe_unused]] A1<float> wind_w_excess(1, n_points);
  [[maybe_unused]] A1<float> vert_len(1, n_points);
  [[maybe_unused]] A1<float> dt_over_rhod_lz(1, n_points);
  [[maybe_unused]] A2<float> linear_qs_super(1, n_points, 1, n_linear_qs_fields);
  [[maybe_unused]] A2<float> flux_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> q_tot(1, n_points);
  [[maybe_unused]] A1<float> par_next_virt_temp(1, n_points);
  [[maybe_unused]] A1<float> dq_prec(1, n_points);
  std::string where_string;
  [[maybe_unused]] lg l_res_source = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_diags = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_fall_in = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_mean_with_core = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  moist_proc_diags_type moist_proc_diags_dummy;
  [[maybe_unused]] A2<float> diags_super_dummy(1, 1, 1, 1);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int j_buoy = uninit_value<int>();
  [[maybe_unused]] int j_wex = uninit_value<int>();
  { const auto _c1 = i_call;
  if (_c1 == i_call_genesis) {
    call_string = (std::string(ftrim(std::string(fadjustl(std::string(draft_string))))) + std::string(", genesis"));
  }
  else if (_c1 == i_call_mean) {
    call_string = (std::string(ftrim(std::string(fadjustl(std::string(draft_string))))) + std::string(", par mean lifting"));
  }
  else if (_c1 == i_call_core) {
    call_string = (std::string(ftrim(std::string(fadjustl(std::string(draft_string))))) + std::string(", par core lifting"));
  }
  else if (_c1 == i_call_det) {
    call_string = (std::string(ftrim(std::string(fadjustl(std::string(draft_string))))) + std::string(", detrained air"));
  }
  }
  l_res_source = (((i_call == i_call_mean) || (i_call == i_call_det)));
  l_diags = ((i_call == i_call_mean));
  l_mean_with_core = (((((i_call == i_call_mean) && l_par_core) && (next_core_fields_p != nullptr)) && (core_mean_ratio_p != nullptr)));
  if ((l_res_source && ((!(res_source_fields_p != nullptr))))) {
    throw std::runtime_error("parcel_dyn: lines 352-356 not ported (not run in the BOMEX reference)");
  }
  if ((l_diags && ((!(((plume_model_diags_p != nullptr) && (diags_super_p != nullptr))))))) {
    throw std::runtime_error("parcel_dyn: lines 360-364 not ported (not run in the BOMEX reference)");
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string((std::string("Start of parcel_dyn call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))))) + std::string("; "))) + std::string("par_next_fields"));
    { const int _e2 = n_fields_tot;
    for (i_field = 1; i_field <= _e2; ++i_field) {
      check_bad_values_cmpr(cmpr, k, &par_next_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
    } }
    if ((res_source_fields_p != nullptr)) {
      where_string = (std::string((std::string((std::string("Start of parcel_dyn call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))))) + std::string("; "))) + std::string("res_source_fields"));
      { const int _e3 = n_fields_tot;
      for (i_field = 1; i_field <= _e3; ++i_field) {
        check_bad_values_cmpr(cmpr, k, &res_source_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), nullptr, nullptr, nullptr);
      } }
    }
  }
  if ((i_call == i_call_core)) {
    j_buoy = j_core_buoy;
    j_wex = j_core_wex;
  } else {
    j_buoy = j_mean_buoy;
    j_wex = j_mean_wex;
  }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    delta_z(ic) = (grid_next(ic, i_height) - grid_prev(ic, i_height));
  } }
  calc_rho_dry(n_points, &par_prev_fields(1, i_temperature), &par_prev_fields(1, i_q_vap), &grid_prev(1, i_pressure), ptr(rho_dry));
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    wind_w_excess(ic) = fsign(wind_w_fac, delta_z(ic));
  } }
  { const int _e6 = n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    delta_t(ic) = (delta_z(ic) / wind_w_excess(ic));
  } }
  { const int _e7 = n_points;
  for (ic = 1; ic <= _e7; ++ic) {
    vert_len(ic) = (par_vert_len_fac * par_radius(ic));
  } }
  { const int _e8 = n_points;
  for (ic = 1; ic <= _e8; ++ic) {
    dt_over_rhod_lz(ic) = (delta_t(ic) / ((rho_dry(ic) * vert_len(ic))));
  } }
  dry_adiabat(n_points, n_points_next, &grid_prev(1, i_pressure), &grid_next(1, i_pressure), &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), &par_next_fields(1, i_temperature));
  { const int _e9 = n_points;
  for (ic = 1; ic <= _e9; ++ic) {
    linear_qs_super(ic, i_ref_temp) = par_next_fields(ic, i_temperature);
  } }
  set_cp_tot(n_points, n_points_next, &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), ptr(cp_tot));
  sat_adjust(n_points, l_update_q_false, &grid_next(1, i_pressure), &linear_qs_super(1, i_ref_temp), &par_next_fields(1, i_q_vap), &par_next_fields(1, i_q_cl), ptr(cp_tot));
  linear_qs_set_ref(n_points, &grid_next(1, i_pressure), ptr(linear_qs_super));
  { const int _e10 = n_cond_species;
  for (i_cond = 1; i_cond <= _e10; ++i_cond) {
    { const int _e11 = n_points;
    for (ic = 1; ic <= _e11; ++ic) {
      flux_cond(ic, i_cond) = zero;
    } }
  } }
  if ((l_res_source && false)) {
    l_fall_in = true;
    precip_res_source(n_points, n_points_env, n_points_res, l_fall_in, ptr(dt_over_rhod_lz), ptr(massflux_d), ptr(flux_cond), ptr(env_k_fields), res_source_fields_p);
  }
  if ((l_tracer && l_tracer_scav)) {
    throw std::runtime_error("parcel_dyn: lines 520-532 not ported (not run in the BOMEX reference)");
  }
  if (l_diags) {
    moist_proc(n_points, n_points_next, ptr(linear_qs_super), ptr(delta_z), ptr(delta_t), ptr(vert_len), ptr(wind_w_excess), ptr(dt_over_rhod_lz), &grid_next(1, i_pressure), &par_prev_fields(1, i_temperature), &env_k_fields(1, i_wind_u), &env_k_fields(1, i_wind_v), &env_k_fields(1, i_wind_w), &env_k_fields(1, i_temperature), &par_next_fields(1, i_wind_u), &par_next_fields(1, i_wind_v), &par_next_fields(1, i_wind_w), &par_next_fields(1, i_temperature), &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), ptr(flux_cond), cmpr, k, std::string(call_string), l_diags, (*plume_model_diags_p).moist_proc, n_points_diag, n_diags_super, diags_super_p);
  } else {
    moist_proc(n_points, n_points_next, ptr(linear_qs_super), ptr(delta_z), ptr(delta_t), ptr(vert_len), ptr(wind_w_excess), ptr(dt_over_rhod_lz), &grid_next(1, i_pressure), &par_prev_fields(1, i_temperature), &env_k_fields(1, i_wind_u), &env_k_fields(1, i_wind_v), &env_k_fields(1, i_wind_w), &env_k_fields(1, i_temperature), &par_next_fields(1, i_wind_u), &par_next_fields(1, i_wind_v), &par_next_fields(1, i_wind_w), &par_next_fields(1, i_temperature), &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), ptr(flux_cond), cmpr, k, std::string(call_string), l_diags, moist_proc_diags_dummy, 1, 1, ptr(diags_super_dummy));
  }
  if ((l_tracer && l_tracer_scav)) {
    throw std::runtime_error("parcel_dyn: lines 584-598 not ported (not run in the BOMEX reference)");
  }
  if ((i_call == i_call_genesis)) {
    { const int _e12 = n_cond_species;
    for (i_cond = 1; i_cond <= _e12; ++i_cond) {
      i_field = ((i_qc_first - 1) + i_cond);
      { const int _e13 = n_points;
      for (ic = 1; ic <= _e13; ++ic) {
        par_next_fields(ic, i_field) = (par_next_fields(ic, i_field) + (flux_cond(ic, i_cond) * dt_over_rhod_lz(ic)));
      } }
    } }
  }
  if (l_cv_cloudfrac) {
    set_par_cloudfrac(n_points, n_points_next, n_points_next, &par_next_fields(1, i_qc_first), &par_next_fields(1, i_cf_liq));
  }
  if (((i_mean_q_cl > i_mean_q_cl_hom) && l_mean_with_core)) {
    calc_mean_q_cl_with_core(n_points, n_points_next, n_fields_tot, &next_core_fields(1, i_q_cl), core_mean_ratio_p, ptr(par_next_fields));
  }
  if (l_res_source) {
    l_fall_in = false;
    precip_res_source(n_points, n_points_next, n_points_res, l_fall_in, ptr(dt_over_rhod_lz), ptr(massflux_d), ptr(flux_cond), ptr(par_next_fields), res_source_fields_p);
  }
  if (l_tracer) {
    throw std::runtime_error("parcel_dyn: lines 656-658 not ported (not run in the BOMEX reference)");
  }
  if ((!(i_call == i_call_det))) {
    calc_qvl_supersat(n_points, n_points_prev, &grid_prev(1, i_pressure), &par_prev_fields(1, i_temperature), &par_prev_fields(1, i_q_vap), &par_prev_fields(1, i_qc_first), ptr(prev_ss), ptr(prev_tvl), nullptr);
    calc_qvl_supersat(n_points, n_points_next, &grid_next(1, i_pressure), &par_next_fields(1, i_temperature), &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), ptr(next_ss), ptr(next_tvl), ptr(linear_qs_super));
    calc_virt_temp(n_points, n_points_next, &par_next_fields(1, i_temperature), &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), ptr(par_next_virt_temp));
    { const int _e14 = n_points;
    for (ic = 1; ic <= _e14; ++ic) {
      sublevs(ic, j_buoy, i_next(ic)) = (par_next_virt_temp(ic) - sublevs(ic, j_env_tv, i_next(ic)));
    } }
    calc_sat_height(n_points, n_points_sublevs, l_mean_with_core, l_down, j_buoy, ptr(prev_ss), ptr(next_ss), ptr(prev_tvl), ptr(next_tvl), ptr(i_next), ptr(i_sat), ptr(sublevs), i_core_sat_p);
  }
  if (((i_call == i_call_mean) || (i_call == i_call_core))) {
    calc_q_tot(n_points, n_points_next, &par_next_fields(1, i_q_vap), &par_next_fields(1, i_qc_first), ptr(q_tot));
    momentum_eqn(n_points, n_fields_tot, l_res_source, l_down, n_points_env, n_points_next, n_points_res, n_points_sublevs, ptr(l_within_bl), ptr(layer_mass_step), ptr(sum_massflux), ptr(massflux_d), ptr(par_radius), ptr(q_tot), ptr(delta_t), ptr(nsq_dry), ptr(sublevs), ptr(i_next), j_wex, &env_k_fields(1, i_wind_u), &par_next_fields(1, i_wind_u), ptr(par_w_drag), res_source_fields_p);
  }
  if (l_diags) {
    if ((*plume_model_diags_p).delta_t.flag) {
      throw std::runtime_error("parcel_dyn: lines 753-756 not ported (not run in the BOMEX reference)");
    }
    if ((*plume_model_diags_p).massflux_d_k.flag) {
      throw std::runtime_error("parcel_dyn: lines 761-764 not ported (not run in the BOMEX reference)");
    }
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string((std::string("End of parcel_dyn call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))))) + std::string("; "))) + std::string("par_next_fields"));
    { const int _e15 = n_fields_tot;
    for (i_field = 1; i_field <= _e15; ++i_field) {
      check_bad_values_cmpr(cmpr, k, &par_next_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
    } }
    if ((res_source_fields_p != nullptr)) {
      where_string = (std::string((std::string((std::string("End of parcel_dyn call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))))) + std::string("; "))) + std::string("res_source_fields"));
      { const int _e16 = n_fields_tot;
      for (i_field = 1; i_field <= _e16; ++i_field) {
        check_bad_values_cmpr(cmpr, k, &res_source_fields(1, i_field), std::string(where_string), std::string(field_names(i_field)), nullptr, nullptr, nullptr);
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
