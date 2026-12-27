// conv_level_step (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/conv_level_step.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/env_half_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_dyn_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/calc_core_mean_ratio.hpp"
#include "science/physics_schemes/comorph/gen/calc_env_nsq.hpp"
#include "science/physics_schemes/comorph/gen/set_ent.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/entrain_fields.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"
#include "science/physics_schemes/comorph/gen/entdet_res_source.hpp"
#include "science/physics_schemes/comorph/gen/init_sublevs.hpp"
#include "science/physics_schemes/comorph/gen/parcel_dyn.hpp"
#include "science/physics_schemes/comorph/gen/set_det.hpp"
#include "science/physics_schemes/comorph/gen/update_edge_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/update_par_radius.hpp"
#include "science/physics_schemes/comorph/gen/set_diag_conv_cloud_a.hpp"
#include "science/physics_schemes/comorph/gen/calc_cape.hpp"

namespace lfric::physics::cm {

// conv_level_step (conv_level_step.f90 lines 30-822)
void conv_level_step(int n_points, int max_points, int n_points_res, int n_points_diag, int n_diags_super, int n_fields_tot, lg l_down, lg l_tracer, lg l_last_level, lg l_to_full_level, lg* l_within_bl_p, float* sum_massflux_p, float max_ent_frac, int* index_ij_p, int ij_first, int ij_last, cmpr_type& cmpr, int k, std::string draft_string, float* grid_prev_super_p, float* grid_next_super_p, float* env_prev_super_p, float* env_next_super_p, float* env_k_fields_p, float* layer_mass_step_p, float* frac_level_step_p, float* delta_tv_p, float* par_conv_super_p, float* par_conv_mean_fields_p, float* par_conv_core_fields_p, float* res_source_super_p, float* res_source_fields_p, float* convcloud_super_p, float* fields_2d_p, plume_model_diags_type& plume_model_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::l_par_core;
  using comorph_constants_mod::i_impl_det;
  using comorph_constants_mod::i_impl_det_indep;
  using comorph_constants_mod::i_impl_det_inter;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_none;
  using comorph_constants_mod::i_cf_conv;
  using comorph_constants_mod::i_cf_conv_coma;
  using comorph_constants_mod::l_calc_cape;
  using comorph_constants_mod::l_calc_mfw_cape;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using env_half_mod::n_env_half;
  using env_half_mod::i_virt_temp;
  using res_source_type_mod::n_res;
  using cloudfracs_type_mod::n_convcloud;
  using fields_2d_mod::n_fields_2d;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_radius;
  using parcel_type_mod::i_massflux_d;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_core_buoy;
  using sublevs_mod::j_env_tv;
  using sublevs_mod::j_delta_tv;
  using sublevs_mod::j_massflux_d;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::n_fields;
  using parcel_dyn_mod::i_call_mean;
  using parcel_dyn_mod::i_call_core;
  using parcel_dyn_mod::i_call_det;
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<float> sum_massflux{sum_massflux_p, 1};
  V1<int> index_ij{index_ij_p, 1};
  V2<float> grid_prev_super{grid_prev_super_p, 1, (max_points), 1, (n_grid)};
  V2<float> grid_next_super{grid_next_super_p, 1, (max_points), 1, (n_grid)};
  V2<float> env_prev_super{env_prev_super_p, 1, (max_points), 1, (n_env_half)};
  V2<float> env_next_super{env_next_super_p, 1, (max_points), 1, (n_env_half)};
  V2<float> env_k_fields{env_k_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V1<float> layer_mass_step{layer_mass_step_p, 1};
  V1<float> frac_level_step{frac_level_step_p, 1};
  V1<float> delta_tv{delta_tv_p, 1};
  V2<float> par_conv_super{par_conv_super_p, 1, (max_points), 1, (n_par)};
  V2<float> par_conv_mean_fields{par_conv_mean_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> par_conv_core_fields{par_conv_core_fields_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> res_source_super{res_source_super_p, 1, (n_points_res), 1, (n_res)};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res), 1, (n_fields_tot)};
  V2<float> convcloud_super{convcloud_super_p, 1, (n_points_res), 1, (n_convcloud)};
  V2<float> fields_2d{fields_2d_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_fields_2d)};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags_super)};
  [[maybe_unused]] A2<float> par_prev_super(1, n_points, 1, n_par);
  [[maybe_unused]] A2<float> par_prev_mean_fields(1, n_points, 1, n_fields);
  [[maybe_unused]] A2<float> par_prev_core_fields(1, n_points, 1, n_fields);
  [[maybe_unused]] A1<float> par_mean_virt_temp(1, n_points);
  [[maybe_unused]] A1<float> par_core_virt_temp(1, n_points);
  [[maybe_unused]] A1<float> par_mean_w_drag(1, n_points);
  [[maybe_unused]] A1<float> par_core_w_drag(1, n_points);
  [[maybe_unused]] A1<float> core_mean_ratio(1, n_points);
  [[maybe_unused]] A1<float> nsq_dry(1, n_points);
  [[maybe_unused]] A2<float> ent_fields(1, n_points, 1, n_fields_tot);
  [[maybe_unused]] A2<float> det_fields(1, n_points, 1, n_fields_tot);
  [[maybe_unused]] A1<float> ent_mass_d(1, n_points);
  [[maybe_unused]] A1<float> det_mass_d(1, n_points);
  [[maybe_unused]] A1<float> core_ent_ratio(1, n_points);
  [[maybe_unused]] A1<float> par_prev_mean_ss(1, n_points);
  [[maybe_unused]] A1<float> par_next_mean_ss(1, n_points);
  [[maybe_unused]] A1<float> par_prev_core_ss(1, n_points);
  [[maybe_unused]] A1<float> par_next_core_ss(1, n_points);
  [[maybe_unused]] A1<float> par_prev_mean_tvl(1, n_points);
  [[maybe_unused]] A1<float> par_next_mean_tvl(1, n_points);
  [[maybe_unused]] A1<float> par_prev_core_tvl(1, n_points);
  [[maybe_unused]] A1<float> par_next_core_tvl(1, n_points);
  [[maybe_unused]] A1<float> sum_massflux_det(1, n_points);
  [[maybe_unused]] A3<float> sublevs(1, n_points, 1, n_sublev_vars, 1, max_sublevs);
  [[maybe_unused]] A1<int> i_next(1, n_points);
  [[maybe_unused]] A1<int> i_sat(1, n_points);
  [[maybe_unused]] A1<int> i_core_sat(1, n_points);
  [[maybe_unused]] int i_next_max = uninit_value<int>();
  [[maybe_unused]] lg l_reverse = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_ent = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_conserved_form = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i_call = uninit_value<int>();
  [[maybe_unused]] V1<float> pressure_k;
  [[maybe_unused]] V1<float> virt_temp_k;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_lev = uninit_value<int>();
  { const int _e1 = n_par;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      par_prev_super(ic, i_field) = par_conv_super(ic, i_field);
    } }
  } }
  { const int _e3 = n_fields;
  for (i_field = 1; i_field <= _e3; ++i_field) {
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      par_prev_mean_fields(ic, i_field) = par_conv_mean_fields(ic, i_field);
    } }
  } }
  if (l_par_core) {
    { const int _e5 = n_fields;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        par_prev_core_fields(ic, i_field) = par_conv_core_fields(ic, i_field);
      } }
    } }
  }
  if ((plume_model_diags.n_diags > 0)) {
    { const int _e7 = plume_model_diags.n_diags_super;
    for (i_field = 1; i_field <= _e7; ++i_field) {
      { const int _e8 = n_points;
      for (ic = 1; ic <= _e8; ++ic) {
        diags_super(ic, i_field) = zero;
      } }
    } }
  }
  if (l_to_full_level) {
    pressure_k = V1<float>{&grid_next_super(1, i_pressure), 1, (max_points) - (1) + 1};
    virt_temp_k = V1<float>{&env_next_super(1, i_virt_temp), 1, (max_points) - (1) + 1};
  } else {
    pressure_k = V1<float>{&grid_prev_super(1, i_pressure), 1, (max_points) - (1) + 1};
    virt_temp_k = V1<float>{&env_prev_super(1, i_virt_temp), 1, (max_points) - (1) + 1};
  }
  calc_virt_temp(n_points, n_points, &par_prev_mean_fields(1, i_temperature), &par_prev_mean_fields(1, i_q_vap), &par_prev_mean_fields(1, i_qc_first), ptr(par_mean_virt_temp));
  if (l_par_core) {
    calc_virt_temp(n_points, n_points, &par_prev_core_fields(1, i_temperature), &par_prev_core_fields(1, i_q_vap), &par_prev_core_fields(1, i_qc_first), ptr(par_core_virt_temp));
    calc_core_mean_ratio(n_points, n_points, l_down, ptr(par_mean_virt_temp), ptr(par_core_virt_temp), ptr(par_prev_super), ptr(core_mean_ratio));
  }
  calc_env_nsq(n_points, max_points, l_to_full_level, &env_prev_super(1, i_virt_temp), &env_next_super(1, i_virt_temp), ptr(grid_prev_super), ptr(grid_next_super), ptr(env_k_fields), ptr(nsq_dry));
  { const auto _c9 = i_impl_det;
  if (_c9 == i_impl_det_indep) {
    throw std::runtime_error("conv_level_step: lines 380-382 not ported (not run in the BOMEX reference)");
  }
  else if (_c9 == i_impl_det_inter) {
    { const int _e10 = n_points;
    for (ic = 1; ic <= _e10; ++ic) {
      sum_massflux_det(ic) = sum_massflux(ic);
    } }
  }
  }
  set_ent(n_points, n_fields_tot, max_points, n_points_diag, n_diags_super, l_to_full_level, max_ent_frac, ptr(par_conv_mean_fields), ptr(env_k_fields), ptr(grid_prev_super), ptr(grid_next_super), ptr(par_conv_super), ptr(l_within_bl), ptr(core_mean_ratio), ptr(layer_mass_step), ptr(sum_massflux), ptr(ent_fields), ptr(ent_mass_d), ptr(core_ent_ratio), plume_model_diags, ptr(diags_super));
  { const int _e11 = n_points;
  for (ic = 1; ic <= _e11; ++ic) {
    par_conv_super(ic, i_massflux_d) = (par_conv_super(ic, i_massflux_d) + ent_mass_d(ic));
  } }
  l_reverse = false;
  fields_k_conserved_vars(n_points, n_points, n_fields_tot, l_reverse, ptr(ent_fields));
  fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_mean_fields));
  if (l_par_core) {
    l_reverse = false;
    fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_core_fields));
    { const int _e12 = n_fields_tot;
    for (i_field = 1; i_field <= _e12; ++i_field) {
      { const int _e13 = n_points;
      for (ic = 1; ic <= _e13; ++ic) {
        det_fields(ic, i_field) = ((core_ent_ratio(ic) * ent_fields(ic, i_field)) + (((one - core_ent_ratio(ic))) * par_conv_mean_fields(ic, i_field)));
      } }
    } }
    entrain_fields(n_points, max_points, n_points, n_fields_tot, ptr(ent_mass_d), &par_conv_super(1, i_massflux_d), ptr(det_fields), ptr(par_conv_core_fields));
    l_reverse = true;
    fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_core_fields));
  }
  entrain_fields(n_points, max_points, n_points, n_fields_tot, ptr(ent_mass_d), &par_conv_super(1, i_massflux_d), ptr(ent_fields), ptr(par_conv_mean_fields));
  l_reverse = true;
  fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_mean_fields));
  if (l_to_full_level) {
    dry_adiabat(n_points, n_points, &grid_prev_super(1, i_pressure), &grid_next_super(1, i_pressure), &ent_fields(1, i_q_vap), &ent_fields(1, i_qc_first), &ent_fields(1, i_temperature));
  }
  l_ent = true;
  entdet_res_source(n_points, n_points, n_points_res, n_fields_tot, l_ent, ptr(ent_mass_d), ptr(ent_fields), ptr(res_source_super), ptr(res_source_fields));
  if (plume_model_diags.ent_mass_d.flag) {
    i_diag = plume_model_diags.ent_mass_d.i_super;
    { const int _e14 = n_points;
    for (ic = 1; ic <= _e14; ++ic) {
      diags_super(ic, i_diag) = ent_mass_d(ic);
    } }
  }
  if ((plume_model_diags.ent_fields.n_diags > 0)) {
    throw std::runtime_error("conv_level_step: lines 517-521 not ported (not run in the BOMEX reference)");
  }
  init_sublevs(n_points, max_points, l_down, &grid_prev_super(1, i_height), &grid_next_super(1, i_height), ptr(env_prev_super), ptr(env_next_super), ptr(par_mean_virt_temp), ptr(par_core_virt_temp), &par_prev_mean_fields(1, i_wind_w), &par_prev_core_fields(1, i_wind_w), ptr(par_prev_super), ptr(par_conv_super), ptr(delta_tv), ptr(sum_massflux_det), ptr(sublevs), ptr(i_next), ptr(i_sat), ptr(i_core_sat));
  if (l_par_core) {
    i_call = i_call_core;
    parcel_dyn(n_points, n_points, max_points, max_points, n_points_res, n_points, 1, 1, n_fields_tot, l_down, l_tracer, cmpr, k, std::string(draft_string), i_call, ptr(grid_prev_super), ptr(grid_next_super), ptr(l_within_bl), ptr(layer_mass_step), ptr(sum_massflux), &par_conv_super(1, i_massflux_d), &par_conv_super(1, i_radius), ptr(env_k_fields), ptr(nsq_dry), &par_prev_core_fields(1, i_temperature), ptr(par_conv_core_fields), ptr(sublevs), ptr(i_next), ptr(i_core_sat), ptr(par_core_w_drag), ptr(par_prev_core_ss), ptr(par_next_core_ss), ptr(par_prev_core_tvl), ptr(par_next_core_tvl), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  }
  i_call = i_call_mean;
  parcel_dyn(n_points, n_points, max_points, max_points, n_points_res, n_points, n_points_diag, n_diags_super, n_fields_tot, l_down, l_tracer, cmpr, k, std::string(draft_string), i_call, ptr(grid_prev_super), ptr(grid_next_super), ptr(l_within_bl), ptr(layer_mass_step), ptr(sum_massflux), &par_conv_super(1, i_massflux_d), &par_conv_super(1, i_radius), ptr(env_k_fields), ptr(nsq_dry), &par_prev_mean_fields(1, i_temperature), ptr(par_conv_mean_fields), ptr(sublevs), ptr(i_next), ptr(i_sat), ptr(par_mean_w_drag), ptr(par_prev_mean_ss), ptr(par_next_mean_ss), ptr(par_prev_mean_tvl), ptr(par_next_mean_tvl), ptr(res_source_fields), &plume_model_diags, ptr(diags_super), ptr(i_core_sat), ptr(par_conv_core_fields), ptr(core_mean_ratio));
  i_next_max = [&]() { int _sum16 = -std::numeric_limits<int>::max(); for (int _i15 = 1; _i15 <= n_points; ++_i15)  _sum16 = std::max<int>(_sum16, (i_next(_i15))); return _sum16; }();
  l_reverse = false;
  fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_mean_fields));
  if (l_par_core) {
    fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_core_fields));
  }
  set_det(n_points, max_points, n_points_res, n_fields_tot, l_down, l_last_level, l_to_full_level, cmpr, k, std::string(draft_string), ptr(sublevs), ptr(i_next), i_next_max, ptr(core_mean_ratio), ptr(par_mean_w_drag), ptr(par_core_w_drag), ptr(res_source_fields), ptr(par_conv_mean_fields), ptr(par_conv_core_fields), ptr(par_prev_super), ptr(par_conv_super), ptr(det_mass_d), ptr(det_fields));
  { const int _e17 = n_points;
  for (ic = 1; ic <= _e17; ++ic) {
    sublevs(ic, j_delta_tv, i_prev) = ((sublevs(ic, j_delta_tv, i_prev) * par_conv_super(ic, i_massflux_d)) / fmax2((par_conv_super(ic, i_massflux_d) + det_mass_d(ic)), min_float));
    { const int _e18 = i_next(ic);
    for (i_lev = (i_prev + 1); i_lev <= _e18; ++i_lev) {
      sublevs(ic, j_delta_tv, i_lev) = sublevs(ic, j_delta_tv, i_prev);
    } }
  } }
  { const int _e19 = i_next_max;
  for (i_lev = i_prev; i_lev <= _e19; ++i_lev) {
    { const int _e20 = n_points;
    for (ic = 1; ic <= _e20; ++ic) {
      sublevs(ic, j_mean_buoy, i_lev) = (sublevs(ic, j_mean_buoy, i_lev) - sublevs(ic, j_delta_tv, i_lev));
    } }
  } }
  if (l_par_core) {
    { const int _e21 = i_next_max;
    for (i_lev = i_prev; i_lev <= _e21; ++i_lev) {
      { const int _e22 = n_points;
      for (ic = 1; ic <= _e22; ++ic) {
        sublevs(ic, j_core_buoy, i_lev) = (sublevs(ic, j_core_buoy, i_lev) - sublevs(ic, j_delta_tv, i_lev));
      } }
    } }
  }
  l_reverse = true;
  fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_mean_fields));
  if (l_par_core) {
    fields_k_conserved_vars(n_points, max_points, n_fields_tot, l_reverse, ptr(par_conv_core_fields));
  }
  if ((!l_to_full_level)) {
    l_reverse = true;
    fields_k_conserved_vars(n_points, n_points, n_fields_tot, l_reverse, ptr(det_fields));
    { const int _e23 = n_fields_tot;
    for (i_field = 1; i_field <= _e23; ++i_field) {
      { const int _e24 = n_points;
      for (ic = 1; ic <= _e24; ++ic) {
        ent_fields(ic, i_field) = det_fields(ic, i_field);
      } }
    } }
    i_call = i_call_det;
    parcel_dyn(n_points, n_points, n_points, max_points, n_points_res, n_points, 1, 1, n_fields_tot, ((!l_down)), l_tracer, cmpr, k, std::string(draft_string), i_call, ptr(grid_next_super), ptr(grid_prev_super), ptr(l_within_bl), ptr(layer_mass_step), ptr(sum_massflux), ptr(det_mass_d), &par_conv_super(1, i_radius), ptr(env_k_fields), ptr(nsq_dry), &ent_fields(1, i_temperature), ptr(det_fields), ptr(sublevs), ptr(i_next), ptr(i_sat), ptr(par_mean_w_drag), ptr(par_prev_mean_ss), ptr(par_next_mean_ss), ptr(par_prev_mean_tvl), ptr(par_next_mean_tvl), ptr(res_source_fields), nullptr, nullptr, nullptr, nullptr, nullptr);
    l_reverse = false;
    fields_k_conserved_vars(n_points, n_points, n_fields_tot, l_reverse, ptr(det_fields));
  }
  l_ent = false;
  entdet_res_source(n_points, n_points, n_points_res, n_fields_tot, l_ent, ptr(det_mass_d), ptr(det_fields), ptr(res_source_super), ptr(res_source_fields));
  if (plume_model_diags.det_mass_d.flag) {
    i_diag = plume_model_diags.det_mass_d.i_super;
    { const int _e25 = n_points;
    for (ic = 1; ic <= _e25; ++ic) {
      diags_super(ic, i_diag) = det_mass_d(ic);
    } }
  }
  if ((plume_model_diags.det_fields.n_diags > 0)) {
    throw std::runtime_error("conv_level_step: lines 736-740 not ported (not run in the BOMEX reference)");
  }
  if (plume_model_diags.core_mean_ratio.flag) {
    throw std::runtime_error("conv_level_step: lines 744-747 not ported (not run in the BOMEX reference)");
  }
  calc_virt_temp(n_points, max_points, &par_conv_mean_fields(1, i_temperature), &par_conv_mean_fields(1, i_q_vap), &par_conv_mean_fields(1, i_qc_first), ptr(par_mean_virt_temp));
  { const int _e26 = n_points;
  for (ic = 1; ic <= _e26; ++ic) {
    sublevs(ic, j_mean_buoy, i_next(ic)) = (par_mean_virt_temp(ic) - ((sublevs(ic, j_env_tv, i_next(ic)) + sublevs(ic, j_delta_tv, i_next(ic)))));
    sublevs(ic, j_massflux_d, i_next(ic)) = par_conv_super(ic, i_massflux_d);
  } }
  update_edge_virt_temp(n_points, max_points, l_down, ptr(core_mean_ratio), ptr(sublevs), ptr(i_next), ptr(par_conv_super));
  update_par_radius(n_points, ptr(det_mass_d), &par_prev_mean_fields(1, i_temperature), &par_conv_mean_fields(1, i_temperature), &par_prev_mean_fields(1, i_q_vap), &par_conv_mean_fields(1, i_q_vap), &grid_prev_super(1, i_pressure), &grid_next_super(1, i_pressure), &par_prev_super(1, i_massflux_d), &par_conv_super(1, i_massflux_d), &par_prev_super(1, i_radius), &par_conv_super(1, i_radius));
  if ((i_convcloud > i_convcloud_none)) {
    if ((i_cf_conv == i_cf_conv_coma)) {
      set_diag_conv_cloud_a(n_points, max_points, n_points_res, n_points, max_points, n_fields_tot, ptr(grid_prev_super), ptr(grid_next_super), ptr(frac_level_step), &env_prev_super(1, i_virt_temp), &env_next_super(1, i_virt_temp), &par_prev_super(1, i_massflux_d), &par_conv_super(1, i_massflux_d), &par_prev_super(1, i_radius), &par_conv_super(1, i_radius), &par_prev_mean_fields(1, i_temperature), ptr(par_conv_mean_fields), ptr(sublevs), ptr(i_next), ptr(i_sat), ptr(convcloud_super));
    } else {
    }
  }
  if ((l_calc_cape || l_calc_mfw_cape)) {
    calc_cape(n_points, ptr(sublevs), ptr(i_next), ptr(l_within_bl), ptr(index_ij), ij_first, ij_last, ptr(fields_2d));
  }
  return;
}

}  // namespace lfric::physics::cm
