// moist_proc (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/moist_proc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"
#include "science/physics_schemes/comorph/gen/moist_proc_conservation.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"
#include "science/physics_schemes/comorph/gen/calc_rho_dry.hpp"
#include "science/physics_schemes/comorph/gen/microphysics_1.hpp"
#include "science/physics_schemes/comorph/gen/phase_change_solve.hpp"
#include "science/physics_schemes/comorph/gen/microphysics_2.hpp"
#include "science/physics_schemes/comorph/gen/fall_out.hpp"

namespace lfric::physics::cm {

// moist_proc (moist_proc.f90 lines 30-518)
void moist_proc(int n_points, int n_points_super, float* linear_qs_p, float* delta_z_p, float* delta_t_p, float* vert_len_p, float* wind_w_excess_p, float* dt_over_rhod_lz_p, float* pressure_p, float* prev_temp_p, float* fallin_wind_u_p, float* fallin_wind_v_p, float* fallin_wind_w_p, float* fallin_temp_p, float* wind_u_p, float* wind_v_p, float* wind_w_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* flux_cond_p, cmpr_type& cmpr, int k, std::string call_string, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::i_check_conservation;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using comorph_constants_mod::min_float;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using linear_qs_mod::i_qsat_liq_ref;
  using linear_qs_mod::i_dqsatdt_liq;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  V2<float> linear_qs{linear_qs_p, 1, (n_points), 1, (n_linear_qs_fields)};
  V1<float> delta_z{delta_z_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> vert_len{vert_len_p, 1};
  V1<float> wind_w_excess{wind_w_excess_p, 1};
  V1<float> dt_over_rhod_lz{dt_over_rhod_lz_p, 1};
  V1<float> pressure{pressure_p, 1};
  V1<float> prev_temp{prev_temp_p, 1};
  V1<float> fallin_wind_u{fallin_wind_u_p, 1};
  V1<float> fallin_wind_v{fallin_wind_v_p, 1};
  V1<float> fallin_wind_w{fallin_wind_w_p, 1};
  V1<float> fallin_temp{fallin_temp_p, 1};
  V1<float> wind_u{wind_u_p, 1};
  V1<float> wind_v{wind_v_p, 1};
  V1<float> wind_w{wind_w_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V2<float> flux_cond{flux_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  [[maybe_unused]] A2<float> q_loc_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A2<float> wf_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A2<float> kq_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A2<float> kt_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A2<float> dq_frz_cond(1, n_points, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> q_tot(1, n_points);
  [[maybe_unused]] A1<float> rho_dry(1, n_points);
  [[maybe_unused]] A1<float> rho_wet(1, n_points);
  [[maybe_unused]] A2<float> cons_vars;
  [[maybe_unused]] A2<int> index_ic(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A1<int> nc(1, n_cond_species);
  std::string field_name;
  std::string where_string;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string("Start of moist_proc call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))));
    field_name = "temperature";
    check_bad_values_cmpr(cmpr, k, ptr(temperature), std::string(where_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
    field_name = "q_vap";
    check_bad_values_cmpr(cmpr, k, ptr(q_vap), std::string(where_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
    { const int _e1 = n_cond_species;
    for (i_cond = 1; i_cond <= _e1; ++i_cond) {
      field_name = (std::string("q_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &q_cond(1, i_cond), std::string(where_string), std::string(field_name), &field_min(((i_qc_first - 1) + i_cond)), &field_max(((i_qc_first - 1) + i_cond)), nullptr);
    } }
  }
  if ((i_check_conservation > i_check_bad_none)) {
    moist_proc_conservation(cmpr, k, std::string(call_string), n_points_super, ptr(dt_over_rhod_lz), ptr(q_cond), ptr(q_vap), ptr(temperature), ptr(wind_u), ptr(wind_v), ptr(wind_w), ptr(flux_cond), ptr(fallin_temp), ptr(fallin_wind_u), ptr(fallin_wind_v), ptr(fallin_wind_w), cons_vars);
  }
  set_cp_tot(n_points, n_points_super, ptr(q_vap), ptr(q_cond), ptr(cp_tot));
  calc_q_tot(n_points, n_points_super, ptr(q_vap), ptr(q_cond), ptr(q_tot));
  calc_rho_dry(n_points, ptr(temperature), ptr(q_vap), ptr(pressure), ptr(rho_dry));
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    rho_wet(ic) = (rho_dry(ic) * ((one + q_tot(ic))));
  } }
  { const int _e3 = n_cond_species;
  for (i_cond = 1; i_cond <= _e3; ++i_cond) {
    nc(i_cond) = 0;
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      if ((flux_cond(ic, i_cond) > zero)) {
        nc(i_cond) = (nc(i_cond) + 1);
        index_ic(nc(i_cond), i_cond) = ic;
      }
    } }
    if ((nc(i_cond) > 0)) {
      throw std::runtime_error("moist_proc: lines 329-337 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e5 = n_cond_species;
  for (i_cond = 1; i_cond <= _e5; ++i_cond) {
    nc(i_cond) = 0;
    { const int _e6 = n_points;
    for (ic = 1; ic <= _e6; ++ic) {
      if ((q_cond(ic, i_cond) > zero)) {
        nc(i_cond) = (nc(i_cond) + 1);
        index_ic(nc(i_cond), i_cond) = ic;
      }
    } }
  } }
  microphysics_1(n_points, n_points_super, ptr(nc), ptr(index_ic), &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), &linear_qs(1, i_dqsatdt_liq), ptr(delta_t), ptr(vert_len), ptr(rho_dry), ptr(rho_wet), ptr(cp_tot), ptr(temperature), ptr(q_vap), ptr(q_cond), ptr(q_loc_cond), ptr(wf_cond), ptr(kq_cond), ptr(kt_cond), ptr(dq_frz_cond), l_diags, moist_proc_diags, n_points_diag, n_diags, ptr(diags_super));
  if (([&]() { int _sum8 = -std::numeric_limits<int>::max(); for (int _i7 = 1; _i7 <= n_cond_species; ++_i7)  _sum8 = std::max<int>(_sum8, (nc(_i7))); return _sum8; }() > 0)) {
    phase_change_solve(n_points, n_points_super, ptr(nc), ptr(index_ic), cmpr, k, std::string(call_string), ptr(linear_qs), ptr(delta_z), ptr(delta_t), ptr(wind_w_excess), ptr(prev_temp), ptr(kq_cond), ptr(kt_cond), ptr(wf_cond), ptr(dq_frz_cond), ptr(q_loc_cond), ptr(q_cond), ptr(cp_tot), ptr(temperature), ptr(q_vap), l_diags, moist_proc_diags, n_points_diag, n_diags, ptr(diags_super));
    microphysics_2(n_points, n_points_super, ptr(nc), ptr(index_ic), ptr(delta_t), ptr(vert_len), ptr(wf_cond), ptr(q_cond), l_diags, moist_proc_diags, n_points_diag, n_diags, ptr(diags_super));
    { const int _e9 = n_cond_species;
    for (i_cond = 1; i_cond <= _e9; ++i_cond) {
      if ((nc(i_cond) > 0)) {
        fall_out_flux(n_points, nc(i_cond), &index_ic(1, i_cond), &wf_cond(1, i_cond), ptr(delta_t), ptr(vert_len), ptr(dt_over_rhod_lz), &q_cond(1, i_cond), &flux_cond(1, i_cond), l_diags, i_cond, moist_proc_diags, n_points_diag, n_diags, ptr(diags_super));
        { const int _e10 = nc(i_cond);
        for (ic2 = 1; ic2 <= _e10; ++ic2) {
          ic = index_ic(ic2, i_cond);
          if ((q_cond(ic, i_cond) < min_float)) {
            q_cond(ic, i_cond) = zero;
          }
        } }
      }
    } }
    if (l_diags) {
      { const int _e11 = n_cond_species;
      for (i_cond = 1; i_cond <= _e11; ++i_cond) {
        if ((nc(i_cond) > 0)) {
          if (moist_proc_diags.diags_cond(i_cond).pt->fall_speed.flag) {
            throw std::runtime_error("moist_proc: lines 467-473 not ported (not run in the BOMEX reference)");
          }
        }
      } }
    }
  }
  if ((i_check_conservation > i_check_bad_none)) {
    moist_proc_conservation(cmpr, k, std::string(call_string), n_points_super, ptr(dt_over_rhod_lz), ptr(q_cond), ptr(q_vap), ptr(temperature), ptr(wind_u), ptr(wind_v), ptr(wind_w), ptr(flux_cond), ptr(temperature), ptr(wind_u), ptr(wind_v), ptr(wind_w), cons_vars);
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string("End of moist_proc call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))));
    field_name = "temperature";
    check_bad_values_cmpr(cmpr, k, ptr(temperature), std::string(where_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
    field_name = "q_vap";
    check_bad_values_cmpr(cmpr, k, ptr(q_vap), std::string(where_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
    { const int _e12 = n_cond_species;
    for (i_cond = 1; i_cond <= _e12; ++i_cond) {
      field_name = (std::string("q_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &q_cond(1, i_cond), std::string(where_string), std::string(field_name), &field_min(((i_qc_first - 1) + i_cond)), &field_max(((i_qc_first - 1) + i_cond)), nullptr);
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
