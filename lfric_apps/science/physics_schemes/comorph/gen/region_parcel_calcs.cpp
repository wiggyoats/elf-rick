// region_parcel_calcs (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/region_parcel_calcs.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_dyn_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_region_cond_fields.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/sat_adjust.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/parcel_dyn.hpp"
#include "science/physics_schemes/comorph/gen/calc_init_mass.hpp"
#include "science/physics_schemes/comorph/gen/calc_init_par_fields.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"

namespace lfric::physics::cm {

// region_parcel_calcs (region_parcel_calcs.f90 lines 35-571)
void region_parcel_calcs(int n_points, int n_points_super, int n_conv_types, int nc, int* index_ic_p, int i_region, lg l_down, cmpr_type& cmpr_init, int k, float* grid_k_p, float* grid_next_p, float* grid_kpdk_p, float* fields_k_p, float* frac_r_k_p, float* temperature_r_k_p, float* q_vap_r_k_p, float* q_cond_loc_k_p, float* virt_temp_k_p, float* virt_temp_kpdk_p, float* cloudfracs_k_p, float* layer_mass_k_p, float* par_radius_p, float* frac_r_t_p, float* rhpert_t_p, float* turb_tl_p, float* turb_qt_p, float* delta_temp_neut_p, float* delta_qvap_neut_p, int& nc2, int* index_ic2_p, float* init_mass_t_p, float* fields_par_p, float* pert_tl_t_p, float* pert_qt_t_p, genesis_diags_type& genesis_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::field_names;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using parcel_type_mod::par_min;
  using parcel_type_mod::par_max;
  using parcel_type_mod::i_massflux_d;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using grid_type_mod::i_pressure;
  using subregion_mod::n_regions;
  using subregion_mod::region_names;
  using cloudfracs_type_mod::n_cloudfracs;
  using cloudfracs_type_mod::i_frac_liq;
  using cloudfracs_type_mod::i_frac_ice;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_mean_buoy;
  using sublevs_mod::j_env_tv;
  using parcel_dyn_mod::i_call_genesis;
  V1<int> index_ic{index_ic_p, 1};
  V2<float> grid_k{grid_k_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_next{grid_next_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kpdk{grid_kpdk_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> fields_k{fields_k_p, 1, (n_points_super), 1, (n_fields)};
  V2<float> frac_r_k{frac_r_k_p, 1, (n_points), 1, (n_regions)};
  V2<float> temperature_r_k{temperature_r_k_p, 1, (n_points), 1, (n_regions)};
  V2<float> q_vap_r_k{q_vap_r_k_p, 1, (n_points), 1, (n_regions)};
  V2<float> q_cond_loc_k{q_cond_loc_k_p, 1, (n_points), 1, (n_cond_species)};
  V1<float> virt_temp_k{virt_temp_k_p, 1};
  V1<float> virt_temp_kpdk{virt_temp_kpdk_p, 1};
  V2<float> cloudfracs_k{cloudfracs_k_p, 1, (n_points_super), 1, (n_cloudfracs)};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> par_radius{par_radius_p, 1};
  V3<float> frac_r_t{frac_r_t_p, 1, (n_points), 1, (n_regions), 1, (n_conv_types)};
  V2<float> rhpert_t{rhpert_t_p, 1, (n_points), 1, (n_conv_types)};
  V1<float> turb_tl{turb_tl_p, 1};
  V1<float> turb_qt{turb_qt_p, 1};
  V1<float> delta_temp_neut{delta_temp_neut_p, 1};
  V1<float> delta_qvap_neut{delta_qvap_neut_p, 1};
  V1<int> index_ic2{index_ic2_p, 1};
  V2<float> init_mass_t{init_mass_t_p, 1, (n_points), 1, (n_conv_types)};
  V2<float> fields_par{fields_par_p, 1, (n_points), i_temperature, (n_fields) - (i_temperature) + 1};
  V2<float> pert_tl_t{pert_tl_t_p, 1, (n_points), 1, (n_conv_types)};
  V2<float> pert_qt_t{pert_qt_t_p, 1, (n_points), 1, (n_conv_types)};
  V2<float> diags_super{diags_super_p, 1, (n_points_super), 1, (genesis_diags.n_diags)};
  const lg l_update_q_true = true;
  const lg l_tracer_false = false;
  [[maybe_unused]] A2<float> fields_par_next(1, nc, 1, n_fields);
  [[maybe_unused]] A2<float> fields_k_cmpr(1, nc, 1, n_fields);
  [[maybe_unused]] A2<float> grid_k_cmpr(1, nc, 1, n_grid);
  [[maybe_unused]] A2<float> grid_kpdk_cmpr(1, nc, 1, n_grid);
  [[maybe_unused]] A1<float> virt_temp_next_cmpr(1, nc);
  [[maybe_unused]] A1<float> par_prev_virt_temp(1, nc);
  [[maybe_unused]] A1<float> par_radius_cmpr(1, nc);
  [[maybe_unused]] A1<float> nsq_cmpr(1, nc);
  [[maybe_unused]] A1<float> interp(1, nc);
  [[maybe_unused]] A1<float> cp_tot(1, nc);
  [[maybe_unused]] A1<lg> l_within_bl(1, nc);
  [[maybe_unused]] A1<float> dummy_zeros(1, nc);
  [[maybe_unused]] A1<float> par_w_drag(1, nc);
  [[maybe_unused]] A1<float> prev_ss(1, nc);
  [[maybe_unused]] A1<float> next_ss(1, nc);
  [[maybe_unused]] A1<float> prev_tvl(1, nc);
  [[maybe_unused]] A1<float> next_tvl(1, nc);
  [[maybe_unused]] A3<float> sublevs(1, nc, 1, n_sublev_vars, 1, max_sublevs);
  [[maybe_unused]] A1<int> i_next(1, nc);
  [[maybe_unused]] A1<int> i_sat(1, nc);
  [[maybe_unused]] int ic2_first = uninit_value<int>();
  [[maybe_unused]] A1<lg> l_init(1, nc);
  cmpr_type cmpr;
  std::string field_name;
  std::string draft_string;
  std::string call_string;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  if (l_down) {
    draft_string = "downdraft";
  } else {
    draft_string = "updraft";
  }
  { const int _e1 = nc;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic(ic2);
    interp(ic2) = (((grid_next(ic, i_height) - grid_k(ic, i_height))) / ((grid_kpdk(ic, i_height) - grid_k(ic, i_height))));
  } }
  { const int _e2 = i_wind_w;
  for (i_field = i_wind_u; i_field <= _e2; ++i_field) {
    { const int _e3 = nc;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      fields_par_next(ic2, i_field) = fields_k(index_ic(ic2), i_field);
    } }
  } }
  { const int _e4 = nc;
  for (ic2 = 1; ic2 <= _e4; ++ic2) {
    ic = index_ic(ic2);
    fields_par_next(ic2, i_temperature) = temperature_r_k(ic, i_region);
    fields_par_next(ic2, i_q_vap) = q_vap_r_k(ic, i_region);
  } }
  set_region_cond_fields(n_points, nc, ptr(index_ic), nc, i_region, ptr(q_cond_loc_k), &cloudfracs_k(1, i_frac_ice), ptr(frac_r_k), ptr(fields_par_next));
  cmpr.n_points = nc;
  cmpr_alloc(cmpr, nc);
  { const int _e5 = nc;
  for (ic2 = 1; ic2 <= _e5; ++ic2) {
    ic = index_ic(ic2);
    cmpr.index_i(ic2) = cmpr_init.index_i(ic);
    cmpr.index_j(ic2) = cmpr_init.index_j(ic);
  } }
  { const int _e6 = n_grid;
  for (i_field = 1; i_field <= _e6; ++i_field) {
    { const int _e7 = nc;
    for (ic2 = 1; ic2 <= _e7; ++ic2) {
      ic = index_ic(ic2);
      grid_k_cmpr(ic2, i_field) = grid_k(ic, i_field);
      grid_kpdk_cmpr(ic2, i_field) = grid_kpdk(ic, i_field);
    } }
  } }
  { const int _e8 = nc;
  for (ic2 = 1; ic2 <= _e8; ++ic2) {
    ic = index_ic(ic2);
    par_radius_cmpr(ic2) = par_radius(ic);
  } }
  { const int _e9 = i_temperature;
  for (i_field = i_wind_u; i_field <= _e9; ++i_field) {
    { const int _e10 = nc;
    for (ic2 = 1; ic2 <= _e10; ++ic2) {
      fields_k_cmpr(ic2, i_field) = fields_k(index_ic(ic2), i_field);
    } }
  } }
  { const int _e11 = nc;
  for (ic2 = 1; ic2 <= _e11; ++ic2) {
    ic = index_ic(ic2);
    virt_temp_next_cmpr(ic2) = ((((one - interp(ic2))) * virt_temp_k(ic)) + (interp(ic2) * virt_temp_kpdk(ic)));
  } }
  { const int _e12 = n_fields;
  for (i_field = i_temperature; i_field <= _e12; ++i_field) {
    { const int _e13 = nc;
    for (ic2 = 1; ic2 <= _e13; ++ic2) {
      fields_par(ic2, i_field) = fields_par_next(ic2, i_field);
    } }
  } }
  { const int _e14 = nc;
  for (ic2 = 1; ic2 <= _e14; ++ic2) {
    dummy_zeros(ic2) = zero;
  } }
  set_cp_tot(nc, nc, &fields_par_next(1, i_q_vap), &fields_par_next(1, i_qc_first), ptr(cp_tot));
  sat_adjust(nc, l_update_q_true, &grid_k_cmpr(1, i_pressure), &fields_par_next(1, i_temperature), &fields_par_next(1, i_q_vap), &fields_par_next(1, i_q_cl), ptr(cp_tot));
  calc_virt_temp(nc, nc, &fields_par_next(1, i_temperature), &fields_par_next(1, i_q_vap), &fields_par_next(1, i_qc_first), ptr(par_prev_virt_temp));
  { const int _e15 = n_sublev_vars;
  for (i_field = 1; i_field <= _e15; ++i_field) {
    { const int _e16 = nc;
    for (ic2 = 1; ic2 <= _e16; ++ic2) {
      sublevs(ic2, i_field, 1) = zero;
      sublevs(ic2, i_field, 2) = zero;
    } }
  } }
  { const int _e17 = nc;
  for (ic2 = 1; ic2 <= _e17; ++ic2) {
    ic = index_ic(ic2);
    i_next(ic2) = 2;
    i_sat(ic2) = 0;
    sublevs(ic2, j_height, i_prev) = grid_k_cmpr(ic2, i_height);
    sublevs(ic2, j_height, i_next(ic2)) = grid_kpdk_cmpr(ic2, i_height);
    sublevs(ic2, j_env_tv, i_prev) = virt_temp_k(ic);
    sublevs(ic2, j_env_tv, i_next(ic2)) = virt_temp_kpdk(ic);
    sublevs(ic2, j_mean_buoy, i_prev) = (par_prev_virt_temp(ic2) - virt_temp_k(ic));
  } }
  call_string = (std::string((std::string(ftrim(std::string(fadjustl(std::string(draft_string))))) + std::string("_genesis_"))) + std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))));
  parcel_dyn(nc, n_points, nc, nc, nc, nc, 1, 1, n_fields, l_down, l_tracer_false, cmpr, k, std::string(call_string), i_call_genesis, ptr(grid_k_cmpr), ptr(grid_kpdk_cmpr), ptr(l_within_bl), ptr(dummy_zeros), ptr(dummy_zeros), ptr(dummy_zeros), ptr(par_radius_cmpr), ptr(fields_k_cmpr), ptr(dummy_zeros), ptr(fields_par), ptr(fields_par_next), ptr(sublevs), ptr(i_next), ptr(i_sat), ptr(par_w_drag), ptr(prev_ss), ptr(next_ss), ptr(prev_tvl), ptr(next_tvl), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
  calc_init_mass(n_points, nc, ptr(index_ic), n_conv_types, i_region, ptr(i_next), ptr(i_sat), ptr(sublevs), ptr(layer_mass_k), &grid_next(1, i_height), ptr(virt_temp_next_cmpr), ptr(frac_r_t), ptr(init_mass_t), ptr(nsq_cmpr));
  if ((genesis_diags.subregion_diags(i_region).n_diags > 0)) {
    throw std::runtime_error("region_parcel_calcs: lines 430-444 not ported (not run in the BOMEX reference)");
  }
  { const int _e18 = nc;
  for (ic2 = 1; ic2 <= _e18; ++ic2) {
    l_init(ic2) = false;
    { const int _e19 = n_conv_types;
    for (i_type = 1; i_type <= _e19; ++i_type) {
      if ((init_mass_t(ic2, i_type) > zero)) l_init(ic2) = true;
    } }
  } }
  ic2_first = 0;
  { const int _e20 = nc;
  for (ic2 = 1; ic2 <= _e20; ++ic2) {
    if ((!l_init(ic2))) {
      ic2_first = ic2;
      goto over_nc_exit;
    }
  } }
  over_nc_exit:;
  if ((ic2_first > 0)) {
    nc2 = 0;
    { const int _e21 = nc;
    for (ic2 = 1; ic2 <= _e21; ++ic2) {
      if (l_init(ic2)) {
        nc2 = (nc2 + 1);
        index_ic2(nc2) = ic2;
      }
    } }
  } else {
    nc2 = nc;
  }
  if ((nc2 > 0)) {
    if ((nc2 < nc)) {
      cmpr.n_points = nc2;
      { const int _e22 = nc2;
      for (ic2 = ic2_first; ic2 <= _e22; ++ic2) {
        cmpr.index_i(ic2) = cmpr.index_i(index_ic2(ic2));
        cmpr.index_j(ic2) = cmpr.index_j(index_ic2(ic2));
      } }
      { const int _e23 = n_fields;
      for (i_field = i_temperature; i_field <= _e23; ++i_field) {
        { const int _e24 = nc2;
        for (ic2 = ic2_first; ic2 <= _e24; ++ic2) {
          fields_par(ic2, i_field) = fields_par(index_ic2(ic2), i_field);
        } }
      } }
      { const int _e25 = n_grid;
      for (i_field = 1; i_field <= _e25; ++i_field) {
        { const int _e26 = nc2;
        for (ic2 = ic2_first; ic2 <= _e26; ++ic2) {
          grid_k_cmpr(ic2, i_field) = grid_k_cmpr(index_ic2(ic2), i_field);
        } }
      } }
      { const int _e27 = nc2;
      for (ic2 = ic2_first; ic2 <= _e27; ++ic2) {
        { const int _e28 = n_conv_types;
        for (i_type = 1; i_type <= _e28; ++i_type) {
          init_mass_t(ic2, i_type) = init_mass_t(index_ic2(ic2), i_type);
        } }
      } }
      { const int _e29 = nc2;
      for (ic2 = 1; ic2 <= _e29; ++ic2) {
        index_ic2(ic2) = index_ic(index_ic2(ic2));
      } }
    } else {
      { const int _e30 = nc2;
      for (ic2 = 1; ic2 <= _e30; ++ic2) {
        index_ic2(ic2) = index_ic(ic2);
      } }
    }
    { const int _e31 = n_conv_types;
    for (i_type = 1; i_type <= _e31; ++i_type) {
      calc_init_par_fields(n_points, nc2, ptr(index_ic2), l_down, i_region, &grid_k_cmpr(1, i_pressure), &cloudfracs_k(1, i_frac_liq), ptr(turb_tl), ptr(turb_qt), ptr(delta_temp_neut), ptr(delta_qvap_neut), &rhpert_t(1, i_type), ptr(fields_par), &pert_tl_t(1, i_type), &pert_qt_t(1, i_type));
    } }
    if ((i_check_bad_values_cmpr > i_check_bad_none)) {
      call_string = (std::string((std::string((std::string("On output from region_parcel_calcs, region: ") + std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))))) + std::string(" "))) + std::string(ftrim(std::string(fadjustl(std::string(draft_string))))));
      { const int _e32 = n_conv_types;
      for (i_type = 1; i_type <= _e32; ++i_type) {
        check_bad_values_cmpr(cmpr, k, &init_mass_t(1, i_type), std::string(call_string), std::string(field_name), &par_min(i_massflux_d), &par_max(i_massflux_d), nullptr);
      } }
      { const int _e33 = n_fields;
      for (i_field = i_temperature; i_field <= _e33; ++i_field) {
        check_bad_values_cmpr(cmpr, k, &fields_par(1, i_field), std::string(call_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
      } }
      { const int _e34 = n_conv_types;
      for (i_type = 1; i_type <= _e34; ++i_type) {
        check_bad_values_cmpr(cmpr, k, &pert_tl_t(1, i_type), std::string(call_string), std::string(field_name), nullptr, nullptr, nullptr);
        check_bad_values_cmpr(cmpr, k, &pert_qt_t(1, i_type), std::string(call_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    }
  }
  cmpr_dealloc(cmpr);
  return;
}

}  // namespace lfric::physics::cm
