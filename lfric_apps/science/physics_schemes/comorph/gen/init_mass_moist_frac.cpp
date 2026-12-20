// init_mass_moist_frac (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/init_mass_moist_frac.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/turb_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"
#include "science/physics_schemes/comorph/gen/calc_turb_parcel.hpp"
#include "science/physics_schemes/comorph/gen/calc_env_regions.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"
#include "science/physics_schemes/comorph/gen/set_dqsatdt.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_par_fields.hpp"
#include "science/physics_schemes/comorph/gen/region_parcel_calcs.hpp"
#include "science/physics_schemes/comorph/gen/cor_init_mass_liq_1.hpp"
#include "science/physics_schemes/comorph/gen/cfl_limit_init_mass.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/add_region_parcel.hpp"
#include "science/physics_schemes/comorph/gen/finalise_init_parcel.hpp"
#include "science/physics_schemes/comorph/gen/parcel_type_mod.hpp"

namespace lfric::physics::cm {

// init_mass_moist_frac (init_mass_moist_frac.f90 lines 48-765)
void init_mass_moist_frac(int n_points, int n_points_super, lg l_tracer, int n_fields_tot, cmpr_type& cmpr_init, int k, lg* l_within_bl_p, float* layer_mass_k_p, float* turb_len_k_p, float* par_radius_amp_p, float* turb_kmh_p, float* turb_kph_p, float* grid_km1_p, float* grid_kmh_p, float* grid_k_p, float* grid_kph_p, float* grid_kp1_p, float* fields_km1_p, float* fields_k_p, float* fields_kp1_p, float* cloudfracs_k_p, float* virt_temp_km1_p, float* virt_temp_k_p, float* virt_temp_kp1_p, parcel_type* updraft_par_gen_p, parcel_type* dndraft_par_gen_p, genesis_diags_type& genesis_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::i_cond_cl;
  using comorph_constants_mod::l_homog_conv_bl;
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::max_ent_frac_up;
  using comorph_constants_mod::max_ent_frac_dn;
  using comorph_constants_mod::par_gen_core_fac;
  using comorph_constants_mod::i_cfl_local;
  using comorph_constants_mod::i_cfl_local_none;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_pressure;
  using parcel_type_mod::i_massflux_d;
  using parcel_type_mod::i_radius;
  using parcel_type_mod::par_min;
  using parcel_type_mod::par_max;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::field_names;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using turb_type_mod::n_turb;
  using cloudfracs_type_mod::n_cloudfracs;
  using subregion_mod::n_regions;
  using subregion_mod::i_liq;
  using subregion_mod::i_mph;
  using subregion_mod::region_names;
  using lat_heat_mod::i_phase_change_evp;
  V1<lg> l_within_bl{l_within_bl_p, 1};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> turb_len_k{turb_len_k_p, 1};
  V1<float> par_radius_amp{par_radius_amp_p, 1};
  V2<float> turb_kmh{turb_kmh_p, 1, (n_points_super), 1, (n_turb)};
  V2<float> turb_kph{turb_kph_p, 1, (n_points_super), 1, (n_turb)};
  V2<float> grid_km1{grid_km1_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kmh{grid_kmh_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_k{grid_k_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kph{grid_kph_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kp1{grid_kp1_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> fields_km1{fields_km1_p, 1, (n_points_super), 1, (n_fields_tot)};
  V2<float> fields_k{fields_k_p, 1, (n_points_super), 1, (n_fields_tot)};
  V2<float> fields_kp1{fields_kp1_p, 1, (n_points_super), 1, (n_fields_tot)};
  V2<float> cloudfracs_k{cloudfracs_k_p, 1, (n_points_super), 1, (n_cloudfracs)};
  V1<float> virt_temp_km1{virt_temp_km1_p, 1};
  V1<float> virt_temp_k{virt_temp_k_p, 1};
  V1<float> virt_temp_kp1{virt_temp_kp1_p, 1};
  V1<parcel_type> updraft_par_gen{updraft_par_gen_p, 1};
  V1<parcel_type> dndraft_par_gen{dndraft_par_gen_p, 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_super), 1, (genesis_diags.n_diags)};
  [[maybe_unused]] A2<float> frac_r_k(1, n_points, 1, n_regions);
  [[maybe_unused]] A2<float> temperature_r_k(1, n_points, 1, n_regions);
  [[maybe_unused]] A2<float> q_vap_r_k(1, n_points, 1, n_regions);
  [[maybe_unused]] A2<float> q_cond_loc_k(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A1<float> delta_temp_neut(1, n_points);
  [[maybe_unused]] A1<float> delta_qvap_neut(1, n_points);
  [[maybe_unused]] A2<float> pert_tl_up_t(1, n_points, 1, n_updraft_types);
  [[maybe_unused]] A2<float> pert_qt_up_t(1, n_points, 1, n_updraft_types);
  [[maybe_unused]] A2<float> pert_tl_dn_t(1, n_points, 1, n_dndraft_types);
  [[maybe_unused]] A2<float> pert_qt_dn_t(1, n_points, 1, n_dndraft_types);
  [[maybe_unused]] A2<float> turb_pert_k(1, n_points, i_wind_u, i_q_vap);
  [[maybe_unused]] A2<float> init_mass_up_t(1, n_points, 1, n_updraft_types);
  [[maybe_unused]] A2<float> init_mass_dn_t(1, n_points, 1, n_dndraft_types);
  [[maybe_unused]] A2<float> fields_par_up(1, n_points, i_temperature, n_fields);
  [[maybe_unused]] A2<float> fields_par_dn(1, n_points, i_temperature, n_fields);
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> l_con(1, n_points);
  [[maybe_unused]] A1<float> tl_k(1, n_points);
  [[maybe_unused]] A1<float> qsat_tl_k(1, n_points);
  [[maybe_unused]] A1<float> dqsatdt(1, n_points);
  [[maybe_unused]] A1<float> dqsatdt_t(1, n_points);
  [[maybe_unused]] A2<float> updraft_rhpert_t(1, n_points, 1, n_updraft_types);
  [[maybe_unused]] A2<float> dndraft_rhpert_t(1, n_points, 1, n_dndraft_types);
  [[maybe_unused]] A3<float> updraft_frac_r_t(1, n_points, 1, n_regions, 1, n_updraft_types);
  [[maybe_unused]] A3<float> dndraft_frac_r_t(1, n_points, 1, n_regions, 1, n_dndraft_types);
  [[maybe_unused]] A1<float> imp_coef(1, n_points);
  [[maybe_unused]] A1<float> work1(1, n_points);
  [[maybe_unused]] A1<float> work2(1, n_points);
  [[maybe_unused]] lg l_down = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_updraft = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_dndraft = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  [[maybe_unused]] int ic2_first = uninit_value<int>();
  [[maybe_unused]] int nc2 = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic2(1, n_points);
  [[maybe_unused]] int nc_up = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_up(1, n_points);
  [[maybe_unused]] int nc_dn = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic_dn(1, n_points);
  std::string call_string;
  cmpr_type cmpr_check;
  std::string field_name;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    { const int _e1 = n_fields_tot;
    for (i_field = 1; i_field <= _e1; ++i_field) {
      call_string = "Start of init_mass_moist_frac, fields_km1";
      check_bad_values_cmpr(cmpr_init, k, &fields_km1(1, i_field), std::string(call_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
      call_string = "Start of init_mass_moist_frac, fields_k";
      check_bad_values_cmpr(cmpr_init, k, &fields_k(1, i_field), std::string(call_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
      call_string = "Start of init_mass_moist_frac, fields_kp1";
      check_bad_values_cmpr(cmpr_init, k, &fields_kp1(1, i_field), std::string(call_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
    } }
  }
  l_updraft = false;
  if ((n_updraft_types > 0)) {
    if ((updraft_par_gen(1).cmpr.n_points > 0)) l_updraft = true;
  }
  l_dndraft = false;
  if ((n_dndraft_types > 0)) {
    if ((dndraft_par_gen(1).cmpr.n_points > 0)) l_dndraft = true;
  }
  calc_turb_parcel(n_points, n_points_super, cmpr_init, k, ptr(grid_km1), ptr(grid_kmh), ptr(grid_k), ptr(grid_kph), ptr(grid_kp1), ptr(fields_km1), ptr(fields_k), ptr(fields_kp1), ptr(turb_kmh), ptr(turb_kph), ptr(turb_pert_k));
  call_string = "genesis_k";
  calc_env_regions(n_points, n_points_super, cmpr_init, k, std::string(call_string), &grid_k(1, i_pressure), ptr(cloudfracs_k), &fields_k(1, i_temperature), &fields_k(1, i_q_vap), &fields_k(1, i_qc_first), ptr(frac_r_k), ptr(temperature_r_k), ptr(q_vap_r_k), ptr(q_cond_loc_k), genesis_diags, ptr(diags_super), ptr(delta_temp_neut), ptr(delta_qvap_neut));
  set_qsat_liq(n_points, &fields_k(1, i_temperature), &grid_k(1, i_pressure), ptr(work1));
  set_dqsatdt_liq(n_points, &fields_k(1, i_temperature), ptr(work1), ptr(dqsatdt_t));
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    tl_k(ic) = fields_k(ic, i_temperature);
  } }
  set_cp_tot(n_points, n_points_super, &fields_k(1, i_q_vap), &fields_k(1, i_qc_first), ptr(cp_tot));
  lat_heat_incr(n_points, n_points, i_phase_change_evp, ptr(cp_tot), ptr(tl_k), nullptr, nullptr, &fields_k(1, i_q_cl));
  set_qsat_liq(n_points, ptr(tl_k), &grid_k(1, i_pressure), ptr(qsat_tl_k));
  set_dqsatdt_liq(n_points, ptr(tl_k), ptr(qsat_tl_k), ptr(dqsatdt));
  set_l_con(n_points, ptr(tl_k), ptr(l_con));
  if (l_updraft) {
    l_down = false;
    { const int _e3 = n_updraft_types;
    for (i_type = 1; i_type <= _e3; ++i_type) {
      set_par_fields(n_points, n_points_super, n_fields_tot, cmpr_init, k, l_tracer, l_down, i_type, ptr(fields_k), ptr(frac_r_k), ptr(par_radius_amp), ptr(turb_pert_k), ptr(turb_len_k), ptr(updraft_par_gen(i_type).par_super), ptr(updraft_par_gen(i_type).mean_super), ptr(updraft_par_gen(i_type).core_super), &updraft_rhpert_t(1, i_type), &updraft_frac_r_t(1, 1, i_type));
    } }
  }
  if (l_dndraft) {
    l_down = true;
    { const int _e4 = n_dndraft_types;
    for (i_type = 1; i_type <= _e4; ++i_type) {
      set_par_fields(n_points, n_points_super, n_fields_tot, cmpr_init, k, l_tracer, l_down, i_type, ptr(fields_k), ptr(frac_r_k), ptr(par_radius_amp), ptr(turb_pert_k), ptr(turb_len_k), ptr(dndraft_par_gen(i_type).par_super), ptr(dndraft_par_gen(i_type).mean_super), ptr(dndraft_par_gen(i_type).core_super), &dndraft_rhpert_t(1, i_type), &dndraft_frac_r_t(1, 1, i_type));
    } }
  }
  { const int _e5 = n_regions;
  for (i_region = 1; i_region <= _e5; ++i_region) {
    nc = 0;
    { const int _e6 = n_points;
    for (ic = 1; ic <= _e6; ++ic) {
      if ((frac_r_k(ic, i_region) > min_delta)) {
        nc = (nc + 1);
        index_ic(nc) = ic;
      }
    } }
    if ((nc > 0)) {
      nc_up = 0;
      nc_dn = 0;
      if (l_updraft) {
        l_down = false;
        region_parcel_calcs(n_points, n_points_super, n_updraft_types, nc, ptr(index_ic), i_region, l_down, cmpr_init, k, ptr(grid_k), ptr(grid_kph), ptr(grid_kp1), ptr(fields_k), ptr(frac_r_k), ptr(temperature_r_k), ptr(q_vap_r_k), ptr(q_cond_loc_k), ptr(virt_temp_k), ptr(virt_temp_kp1), ptr(cloudfracs_k), ptr(layer_mass_k), &updraft_par_gen(1).par_super(updraft_par_gen(1).par_super.lb(1), i_radius), ptr(updraft_frac_r_t), ptr(updraft_rhpert_t), &turb_pert_k(1, i_temperature), &turb_pert_k(1, i_q_vap), ptr(delta_temp_neut), ptr(delta_qvap_neut), nc_up, ptr(index_ic_up), ptr(init_mass_up_t), ptr(fields_par_up), ptr(pert_tl_up_t), ptr(pert_qt_up_t), genesis_diags, ptr(diags_super));
      }
      if (l_dndraft) {
        if (l_homog_conv_bl) {
          ic2_first = 0;
          { const int _e7 = nc;
          for (ic2 = 1; ic2 <= _e7; ++ic2) {
            if (l_within_bl(index_ic(ic2))) {
              ic2_first = ic2;
              goto over_nc_exit;
            }
          } }
          over_nc_exit:;
          if ((ic2_first > 0)) {
            nc2 = 0;
            { const int _e8 = nc;
            for (ic2 = 1; ic2 <= _e8; ++ic2) {
              if ((!l_within_bl(index_ic(ic2)))) {
                nc2 = (nc2 + 1);
                index_ic2(nc2) = ic2;
              }
            } }
          } else {
            nc2 = nc;
          }
          if ((nc2 > 0)) {
            if ((nc2 < nc)) {
              { const int _e9 = nc2;
              for (ic2 = ic2_first; ic2 <= _e9; ++ic2) {
                index_ic(ic2) = index_ic(index_ic2(ic2));
              } }
            }
          }
          nc = nc2;
        }
        if ((nc > 0)) {
          l_down = true;
          region_parcel_calcs(n_points, n_points_super, n_dndraft_types, nc, ptr(index_ic), i_region, l_down, cmpr_init, k, ptr(grid_k), ptr(grid_kmh), ptr(grid_km1), ptr(fields_k), ptr(frac_r_k), ptr(temperature_r_k), ptr(q_vap_r_k), ptr(q_cond_loc_k), ptr(virt_temp_k), ptr(virt_temp_km1), ptr(cloudfracs_k), ptr(layer_mass_k), &dndraft_par_gen(1).par_super(dndraft_par_gen(1).par_super.lb(1), i_radius), ptr(dndraft_frac_r_t), ptr(dndraft_rhpert_t), &turb_pert_k(1, i_temperature), &turb_pert_k(1, i_q_vap), ptr(delta_temp_neut), ptr(delta_qvap_neut), nc_dn, ptr(index_ic_dn), ptr(init_mass_dn_t), ptr(fields_par_dn), ptr(pert_tl_dn_t), ptr(pert_qt_dn_t), genesis_diags, ptr(diags_super));
        }
      }
      if (((((i_region == i_liq) || (i_region == i_mph))) && (((nc_up > 0) || (nc_dn > 0))))) {
        cor_init_mass_liq_1(n_points, n_points_super, nc_up, ptr(index_ic_up), nc_dn, ptr(index_ic_dn), &frac_r_k(1, i_region), ptr(layer_mass_k), &q_cond_loc_k(1, i_cond_cl), ptr(cp_tot), ptr(l_con), ptr(dqsatdt), ptr(dqsatdt_t), ptr(fields_par_up), ptr(fields_par_dn), ptr(pert_tl_up_t), ptr(pert_qt_up_t), ptr(pert_tl_dn_t), ptr(pert_qt_dn_t), ptr(grid_km1), ptr(grid_k), ptr(grid_kp1), ptr(fields_km1), ptr(fields_kp1), ptr(init_mass_up_t), ptr(init_mass_dn_t), ptr(imp_coef));
      }
      if ((i_cfl_local > i_cfl_local_none)) {
        if ((nc_up > 0)) {
          cfl_limit_init_mass(n_points, nc_up, ptr(index_ic_up), n_updraft_types, max_ent_frac_up, ptr(l_within_bl), ptr(layer_mass_k), &frac_r_k(1, i_region), ptr(init_mass_up_t));
        }
        if ((nc_dn > 0)) {
          cfl_limit_init_mass(n_points, nc_dn, ptr(index_ic_dn), n_dndraft_types, max_ent_frac_dn, ptr(l_within_bl), ptr(layer_mass_k), &frac_r_k(1, i_region), ptr(init_mass_dn_t));
        }
      }
      if ((i_check_bad_values_cmpr > i_check_bad_none)) {
        if ((nc_up > 0)) {
          call_string = (std::string((std::string("init_mass_moist_frac, region: ") + std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))))) + std::string(" updraft"));
          cmpr_alloc(cmpr_check, nc_up);
          cmpr_check.n_points = nc_up;
          { const int _e10 = nc_up;
          for (ic2 = 1; ic2 <= _e10; ++ic2) {
            ic = index_ic_up(ic2);
            cmpr_check.index_i(ic2) = cmpr_init.index_i(ic);
            cmpr_check.index_j(ic2) = cmpr_init.index_j(ic);
          } }
          { const int _e11 = n_updraft_types;
          for (i_type = 1; i_type <= _e11; ++i_type) {
            check_bad_values_cmpr(cmpr_check, k, &init_mass_up_t(1, i_type), std::string(call_string), std::string(field_name), &par_min(i_massflux_d), &par_max(i_massflux_d), nullptr);
          } }
          { const int _e12 = n_fields;
          for (i_field = i_temperature; i_field <= _e12; ++i_field) {
            check_bad_values_cmpr(cmpr_check, k, &fields_par_up(1, i_field), std::string(call_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
          } }
          { const int _e13 = n_updraft_types;
          for (i_type = 1; i_type <= _e13; ++i_type) {
            { const int _e14 = nc_up;
            for (ic2 = 1; ic2 <= _e14; ++ic2) {
              work1(ic2) = (fields_par_up(ic2, i_temperature) + (par_gen_core_fac * pert_tl_up_t(ic2, i_type)));
              work2(ic2) = (fields_par_up(ic2, i_q_vap) + (par_gen_core_fac * pert_qt_up_t(ic2, i_type)));
            } }
            check_bad_values_cmpr(cmpr_check, k, ptr(work1), std::string(call_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
            check_bad_values_cmpr(cmpr_check, k, ptr(work2), std::string(call_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
          } }
          cmpr_dealloc(cmpr_check);
        }
        if ((nc_dn > 0)) {
          call_string = (std::string((std::string("init_mass_moist_frac, region: ") + std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))))) + std::string(" dndraft"));
          cmpr_alloc(cmpr_check, nc_dn);
          cmpr_check.n_points = nc_dn;
          { const int _e15 = nc_dn;
          for (ic2 = 1; ic2 <= _e15; ++ic2) {
            ic = index_ic_dn(ic2);
            cmpr_check.index_i(ic2) = cmpr_init.index_i(ic);
            cmpr_check.index_j(ic2) = cmpr_init.index_j(ic);
          } }
          { const int _e16 = n_dndraft_types;
          for (i_type = 1; i_type <= _e16; ++i_type) {
            check_bad_values_cmpr(cmpr_check, k, &init_mass_dn_t(1, i_type), std::string(call_string), std::string(field_name), &par_min(i_massflux_d), &par_max(i_massflux_d), nullptr);
          } }
          { const int _e17 = n_fields;
          for (i_field = i_temperature; i_field <= _e17; ++i_field) {
            check_bad_values_cmpr(cmpr_check, k, &fields_par_dn(1, i_field), std::string(call_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr);
          } }
          { const int _e18 = n_dndraft_types;
          for (i_type = 1; i_type <= _e18; ++i_type) {
            { const int _e19 = nc_dn;
            for (ic2 = 1; ic2 <= _e19; ++ic2) {
              work1(ic2) = (fields_par_dn(ic2, i_temperature) + (par_gen_core_fac * pert_tl_dn_t(ic2, i_type)));
              work2(ic2) = (fields_par_dn(ic2, i_q_vap) + (par_gen_core_fac * pert_qt_dn_t(ic2, i_type)));
            } }
            check_bad_values_cmpr(cmpr_check, k, ptr(work1), std::string(call_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
            check_bad_values_cmpr(cmpr_check, k, ptr(work2), std::string(call_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
          } }
          cmpr_dealloc(cmpr_check);
        }
      }
      if ((nc_up > 0)) {
        { const int _e20 = n_updraft_types;
        for (i_type = 1; i_type <= _e20; ++i_type) {
          add_region_parcel(n_points, nc_up, ptr(index_ic_up), &init_mass_up_t(1, i_type), ptr(fields_par_up), &pert_tl_up_t(1, i_type), &pert_qt_up_t(1, i_type), ptr(updraft_par_gen(i_type).par_super), ptr(updraft_par_gen(i_type).mean_super), ptr(updraft_par_gen(i_type).core_super));
        } }
      }
      if ((nc_dn > 0)) {
        { const int _e21 = n_dndraft_types;
        for (i_type = 1; i_type <= _e21; ++i_type) {
          add_region_parcel(n_points, nc_dn, ptr(index_ic_dn), &init_mass_dn_t(1, i_type), ptr(fields_par_dn), &pert_tl_dn_t(1, i_type), &pert_qt_dn_t(1, i_type), ptr(dndraft_par_gen(i_type).par_super), ptr(dndraft_par_gen(i_type).mean_super), ptr(dndraft_par_gen(i_type).core_super));
        } }
      }
    }
  } }
  if (l_updraft) {
    { const int _e22 = n_updraft_types;
    for (i_type = 1; i_type <= _e22; ++i_type) {
      nc = 0;
      { const int _e23 = n_points;
      for (ic = 1; ic <= _e23; ++ic) {
        if ((updraft_par_gen(i_type).par_super(ic, i_massflux_d) > zero)) {
          nc = (nc + 1);
          index_ic(nc) = ic;
        }
      } }
      if ((nc > 0)) {
        l_down = false;
        finalise_init_parcel(n_points, nc, ptr(index_ic), &fields_k(1, i_q_vap), ptr(updraft_par_gen(i_type).mean_super), ptr(updraft_par_gen(i_type).core_super));
      }
    } }
  }
  if (l_dndraft) {
    { const int _e24 = n_dndraft_types;
    for (i_type = 1; i_type <= _e24; ++i_type) {
      nc = 0;
      { const int _e25 = n_points;
      for (ic = 1; ic <= _e25; ++ic) {
        if ((dndraft_par_gen(i_type).par_super(ic, i_massflux_d) > zero)) {
          nc = (nc + 1);
          index_ic(nc) = ic;
        }
      } }
      if ((nc > 0)) {
        l_down = true;
        finalise_init_parcel(n_points, nc, ptr(index_ic), &fields_k(1, i_q_vap), ptr(dndraft_par_gen(i_type).mean_super), ptr(dndraft_par_gen(i_type).core_super));
      }
    } }
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    if (l_updraft) {
      call_string = "End of init_mass_moist_frac; updraft_par_gen";
      { const int _e26 = n_updraft_types;
      for (i_type = 1; i_type <= _e26; ++i_type) {
        parcel_check_bad_values(updraft_par_gen(i_type), n_fields_tot, k, std::string(call_string));
      } }
    }
    if (l_dndraft) {
      call_string = "End of init_mass_moist_frac; dndraft_par_gen";
      { const int _e27 = n_dndraft_types;
      for (i_type = 1; i_type <= _e27; ++i_type) {
        parcel_check_bad_values(dndraft_par_gen(i_type), n_fields_tot, k, std::string(call_string));
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
