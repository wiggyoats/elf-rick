// phase_change_solve (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/phase_change_solve.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/modules/phase_change_coefs_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_phase_change_coefs.hpp"
#include "science/physics_schemes/comorph/gen/solve_tq.hpp"
#include "science/physics_schemes/comorph/gen/melt_ctl.hpp"
#include "science/physics_schemes/comorph/gen/proc_incr.hpp"
#include "science/physics_schemes/comorph/gen/check_negatives.hpp"
#include "science/physics_schemes/comorph/gen/moist_proc_consistency.hpp"

namespace lfric::physics::cm {

// phase_change_solve (phase_change_solve.f90 lines 43-860)
void phase_change_solve(int n_points, int n_points_super, int* nc_p, int* index_ic_p, cmpr_type& cmpr, int k, std::string call_string, float* linear_qs_p, float* delta_z_p, float* delta_t_p, float* wind_w_p, float* prev_temp_p, float* kq_cond_p, float* kt_cond_p, float* wf_cond_p, float* dq_frz_cond_p, float* q_loc_cond_p, float* q_cond_p, float* cp_tot_p, float* temperature_p, float* q_vap_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::n_cond_species_liq;
  using comorph_constants_mod::n_cond_species_ice;
  using comorph_constants_mod::indi_thresh;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::sqrt_min_delta;
  using comorph_constants_mod::i_check_imp_consistent;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using linear_qs_mod::i_qsat_liq_ref;
  using linear_qs_mod::i_qsat_ice_ref;
  using linear_qs_mod::i_dqsatdt_liq;
  using linear_qs_mod::i_dqsatdt_ice;
  using phase_change_coefs_mod::n_coefs;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using lat_heat_mod::i_phase_change_con;
  using lat_heat_mod::i_phase_change_dep;
  using lat_heat_mod::i_phase_change_mlt;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> linear_qs{linear_qs_p, 1, (n_points), 1, (n_linear_qs_fields)};
  V1<float> delta_z{delta_z_p, 1};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> wind_w{wind_w_p, 1};
  V1<float> prev_temp{prev_temp_p, 1};
  V2<float> kq_cond{kq_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> kt_cond{kt_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> wf_cond{wf_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> dq_frz_cond{dq_frz_cond_p, 1, (n_points), (n_cond_species_liq + 1), (n_cond_species) - ((n_cond_species_liq + 1)) + 1};
  V2<float> q_loc_cond{q_loc_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> cp_tot{cp_tot_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  const lg l_full_do_true = true;
  const float max_cond_coef = (one / sqrt_min_delta);
  [[maybe_unused]] A1<float> l_con(1, n_points);
  [[maybe_unused]] A1<float> l_sub(1, n_points);
  [[maybe_unused]] A1<float> l_fus(1, n_points);
  [[maybe_unused]] A1<float> imp_temp(1, n_points);
  [[maybe_unused]] A1<float> imp_q_vap(1, n_points);
  [[maybe_unused]] A2<float> coefs_temp(1, n_points, 1, n_coefs);
  [[maybe_unused]] A2<float> coefs_q_vap(1, n_points, 1, n_coefs);
  [[maybe_unused]] A3<float> coefs_cond(1, n_points, 1, n_coefs, 1, n_cond_species);
  [[maybe_unused]] A3<float> coefs_melt(1, n_points, 1, n_coefs, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A3<float> coefs_cond_m(1, n_points, 1, n_coefs, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A2<float> dq_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] A2<float> dq_melt(1, n_points, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A2<lg> l_melt(1, n_points, (n_cond_species_liq + 1), n_cond_species);
  [[maybe_unused]] A1<lg> l_full_do(1, n_cond_species);
  [[maybe_unused]] lg l_ice = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int i_dqsatdt = uninit_value<int>();
  std::string field_name;
  std::string where_string;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_liq = uninit_value<int>();
  [[maybe_unused]] int i_ice = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  [[maybe_unused]] int i_coef = uninit_value<int>();
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string("Start of phase_change_solve call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))));
    field_name = "temperature";
    check_bad_values_cmpr(cmpr, k, ptr(temperature), std::string(where_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
    field_name = "q_vap";
    check_bad_values_cmpr(cmpr, k, ptr(q_vap), std::string(where_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
    { const int _e1 = n_cond_species;
    for (i_cond = 1; i_cond <= _e1; ++i_cond) {
      field_name = (std::string("q_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &q_cond(1, i_cond), std::string(where_string), std::string(field_name), &field_min(((i_qc_first - 1) + i_cond)), cm_tmp((field_max(((i_qc_first - 1) + i_cond)) * 100.0f)), nullptr);
    } }
    { const int _e2 = n_cond_species;
    for (i_cond = 1; i_cond <= _e2; ++i_cond) {
      field_name = (std::string("kq_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &kq_cond(1, i_cond), std::string(where_string), std::string(field_name), cm_tmp(zero), nullptr, nullptr);
    } }
    { const int _e3 = n_cond_species;
    for (i_cond = 1; i_cond <= _e3; ++i_cond) {
      field_name = (std::string("kt_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &kt_cond(1, i_cond), std::string(where_string), std::string(field_name), cm_tmp(zero), nullptr, nullptr);
    } }
    { const int _e4 = n_cond_species;
    for (i_cond = 1; i_cond <= _e4; ++i_cond) {
      field_name = (std::string("wf_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &wf_cond(1, i_cond), std::string(where_string), std::string(field_name), cm_tmp(zero), nullptr, nullptr);
    } }
    { const int _e5 = n_cond_species;
    for (i_cond = 1; i_cond <= _e5; ++i_cond) {
      field_name = (std::string("q_loc_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &q_loc_cond(1, i_cond), std::string(where_string), std::string(field_name), &field_min(((i_qc_first - 1) + i_cond)), &field_max(((i_qc_first - 1) + i_cond)), nullptr);
    } }
    { const int _e6 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e6; ++i_ice) {
      field_name = (std::string("dq_frz_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_ice).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &dq_frz_cond(1, i_ice), std::string(where_string), std::string(field_name), cm_tmp(zero), nullptr, nullptr);
    } }
  }
  { const int _e7 = n_cond_species;
  for (i_cond = 1; i_cond <= _e7; ++i_cond) {
    l_full_do(i_cond) = (static_cast<float>(nc(i_cond)) > (indi_thresh * static_cast<float>(n_points)));
  } }
  { const int _e8 = n_cond_species;
  for (i_cond = 1; i_cond <= _e8; ++i_cond) {
    { const int _e9 = n_points;
    for (ic = 1; ic <= _e9; ++ic) {
      dq_cond(ic, i_cond) = zero;
    } }
  } }
  { const int _e10 = n_cond_species;
  for (i_ice = (n_cond_species_liq + 1); i_ice <= _e10; ++i_ice) {
    { const int _e11 = n_points;
    for (ic = 1; ic <= _e11; ++ic) {
      dq_melt(ic, i_ice) = zero;
      l_melt(ic, i_ice) = false;
    } }
  } }
  set_l_con(n_points, ptr(temperature), ptr(l_con));
  set_l_sub(n_points, ptr(temperature), ptr(l_sub));
  set_l_fus(n_points, ptr(temperature), ptr(l_fus));
  { const int _e12 = n_cond_species;
  for (i_cond = 1; i_cond <= _e12; ++i_cond) {
    if ((nc(i_cond) > 0)) {
      if (l_full_do(i_cond)) {
        { const int _e13 = n_points;
        for (ic = 1; ic <= _e13; ++ic) {
          kq_cond(ic, i_cond) = (kq_cond(ic, i_cond) * delta_t(ic));
          kt_cond(ic, i_cond) = (kt_cond(ic, i_cond) * delta_t(ic));
        } }
        { const int _e14 = n_points;
        for (ic = 1; ic <= _e14; ++ic) {
          kq_cond(ic, i_cond) = fmin2(kq_cond(ic, i_cond), max_cond_coef);
        } }
      } else {
        throw std::runtime_error("phase_change_solve: lines 362-368 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  calc_phase_change_coefs(n_points, ptr(nc), ptr(index_ic), ptr(l_full_do), &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), &linear_qs(1, i_qsat_ice_ref), &linear_qs(1, i_dqsatdt_liq), &linear_qs(1, i_dqsatdt_ice), ptr(l_con), ptr(l_sub), ptr(l_fus), ptr(cp_tot), ptr(delta_t), ptr(delta_z), ptr(wind_w), ptr(prev_temp), ptr(kq_cond), ptr(kt_cond), ptr(wf_cond), ptr(q_loc_cond), ptr(dq_frz_cond), ptr(q_vap), ptr(coefs_cond), ptr(coefs_melt), ptr(coefs_cond_m), ptr(coefs_temp), ptr(coefs_q_vap));
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string("phase_change_solve, call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))))) + std::string("; after calc_phase_change_coefs"));
    { const int _e15 = n_cond_species;
    for (i_cond = 1; i_cond <= _e15; ++i_cond) {
      { const int _e16 = n_coefs;
      for (i_coef = 1; i_coef <= _e16; ++i_coef) {
        field_name = (std::string((std::string((std::string("coefs_cond_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))))) + std::string("_c"))) + std::string(ftrim(std::string(fadjustl(std::string(field_name))))));
        check_bad_values_cmpr(cmpr, k, &coefs_cond(1, i_coef, i_cond), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    } }
    { const int _e17 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e17; ++i_ice) {
      { const int _e18 = n_coefs;
      for (i_coef = 1; i_coef <= _e18; ++i_coef) {
        field_name = (std::string((std::string((std::string("coefs_melt_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_ice).pt->cond_name))))))) + std::string("_c"))) + std::string(ftrim(std::string(fadjustl(std::string(field_name))))));
        check_bad_values_cmpr(cmpr, k, &coefs_melt(1, i_coef, i_ice), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    } }
  }
  solve_tq(n_points, l_full_do_true, &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), ptr(coefs_temp), ptr(coefs_q_vap), ptr(temperature), ptr(q_vap), ptr(imp_temp), ptr(imp_q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_cond), ptr(coefs_cond_m), ptr(coefs_melt), nullptr, nullptr);
  if ((n_cond_species_ice > 0)) {
    if (([&]() { int _sum20 = -std::numeric_limits<int>::max(); for (int _i19 = (n_cond_species_liq + 1); _i19 <= n_cond_species; ++_i19)  _sum20 = std::max<int>(_sum20, (nc(_i19))); return _sum20; }() > 0)) {
      melt_ctl(n_points, ptr(nc), ptr(index_ic), ptr(linear_qs), ptr(cp_tot), ptr(l_sub), ptr(l_fus), ptr(temperature), ptr(q_vap), ptr(kq_cond), ptr(kt_cond), ptr(coefs_melt), ptr(coefs_cond), ptr(coefs_cond_m), ptr(dq_melt), ptr(l_melt), ptr(coefs_temp), ptr(coefs_q_vap), ptr(imp_temp), ptr(imp_q_vap), nullptr, nullptr, nullptr);
    }
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string((std::string("phase_change_solve, call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))))) + std::string("; after melt_ctl"));
    { const int _e21 = n_cond_species;
    for (i_cond = 1; i_cond <= _e21; ++i_cond) {
      { const int _e22 = n_coefs;
      for (i_coef = 1; i_coef <= _e22; ++i_coef) {
        field_name = (std::string((std::string((std::string("coefs_cond_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))))) + std::string("_c"))) + std::string(ftrim(std::string(fadjustl(std::string(field_name))))));
        check_bad_values_cmpr(cmpr, k, &coefs_cond(1, i_coef, i_cond), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    } }
    { const int _e23 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e23; ++i_ice) {
      { const int _e24 = n_coefs;
      for (i_coef = 1; i_coef <= _e24; ++i_coef) {
        field_name = (std::string((std::string((std::string("coefs_melt_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_ice).pt->cond_name))))))) + std::string("_c"))) + std::string(ftrim(std::string(fadjustl(std::string(field_name))))));
        check_bad_values_cmpr(cmpr, k, &coefs_melt(1, i_coef, i_ice), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    } }
  }
  { const int _e25 = n_cond_species;
  for (i_cond = 1; i_cond <= _e25; ++i_cond) {
    if ((nc(i_cond) > 0)) {
      proc_incr(n_points, nc(i_cond), &index_ic(1, i_cond), l_full_do(i_cond), ptr(imp_temp), ptr(imp_q_vap), &coefs_cond(1, 1, i_cond), &dq_cond(1, i_cond));
    }
  } }
  check_negatives(n_points, n_points_super, ptr(nc), ptr(index_ic), ptr(linear_qs), ptr(cp_tot), ptr(l_con), ptr(l_sub), ptr(l_fus), ptr(temperature), ptr(q_vap), ptr(q_cond), ptr(kq_cond), ptr(kt_cond), ptr(coefs_melt), ptr(coefs_cond), ptr(coefs_cond_m), ptr(dq_cond), ptr(dq_melt), ptr(l_melt), ptr(coefs_temp), ptr(coefs_q_vap), ptr(imp_temp), ptr(imp_q_vap));
  if ((i_check_imp_consistent > i_check_bad_none)) {
    moist_proc_consistency_1(cmpr, k, std::string(call_string), ptr(nc), ptr(index_ic), ptr(l_full_do), ptr(linear_qs), ptr(imp_temp), ptr(imp_q_vap), ptr(coefs_cond), ptr(kq_cond), ptr(dq_cond));
  }
  { const int _e26 = n_cond_species_liq;
  for (i_liq = 1; i_liq <= _e26; ++i_liq) {
    if ((nc(i_liq) > 0)) {
      if (l_full_do(i_liq)) {
        { const int _e27 = n_points;
        for (ic = 1; ic <= _e27; ++ic) {
          q_cond(ic, i_liq) = (q_cond(ic, i_liq) + dq_cond(ic, i_liq));
          q_vap(ic) = (q_vap(ic) - dq_cond(ic, i_liq));
        } }
        lat_heat_incr(n_points, nc(i_liq), i_phase_change_con, ptr(cp_tot), ptr(temperature), nullptr, nullptr, &dq_cond(1, i_liq));
      } else {
        throw std::runtime_error("phase_change_solve: lines 577-586 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  if ((n_cond_species_ice > 0)) {
    { const int _e28 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e28; ++i_ice) {
      if ((nc(i_ice) > 0)) {
        if (l_full_do(i_ice)) {
          { const int _e29 = n_points;
          for (ic = 1; ic <= _e29; ++ic) {
            q_cond(ic, i_ice) = (q_cond(ic, i_ice) + dq_cond(ic, i_ice));
            q_vap(ic) = (q_vap(ic) - dq_cond(ic, i_ice));
          } }
          lat_heat_incr(n_points, nc(i_ice), i_phase_change_dep, ptr(cp_tot), ptr(temperature), nullptr, nullptr, &dq_cond(1, i_ice));
          i_liq = cond_params(i_ice).pt->i_cond_frzmlt;
          { const int _e30 = n_points;
          for (ic = 1; ic <= _e30; ++ic) {
            q_cond(ic, i_ice) = (q_cond(ic, i_ice) - dq_melt(ic, i_ice));
            q_cond(ic, i_liq) = (q_cond(ic, i_liq) + dq_melt(ic, i_ice));
          } }
          lat_heat_incr(n_points, nc(i_ice), i_phase_change_mlt, ptr(cp_tot), ptr(temperature), nullptr, nullptr, &dq_melt(1, i_ice));
        } else {
          throw std::runtime_error("phase_change_solve: lines 617-638 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  }
  { const int _e31 = n_cond_species;
  for (i_cond = 1; i_cond <= _e31; ++i_cond) {
    if ((nc(i_cond) > 0)) {
      { const int _e32 = nc(i_cond);
      for (ic2 = 1; ic2 <= _e32; ++ic2) {
        ic = index_ic(ic2, i_cond);
        q_cond(ic, i_cond) = fmax2(q_cond(ic, i_cond), zero);
      } }
    }
  } }
  if ((i_check_imp_consistent > i_check_bad_none)) {
    moist_proc_consistency_2(cmpr, k, std::string(call_string), ptr(imp_temp), ptr(imp_q_vap), ptr(temperature), ptr(q_vap), &linear_qs(1, i_ref_temp), &linear_qs(1, i_qsat_liq_ref), ptr(dq_cond), ptr(dq_melt), ptr(cp_tot));
  }
  if (l_diags) {
    { const int _e33 = n_cond_species;
    for (i_cond = 1; i_cond <= _e33; ++i_cond) {
      if ((nc(i_cond) > 0)) {
        if (moist_proc_diags.diags_cond(i_cond).pt->dq_cond.flag) {
          throw std::runtime_error("phase_change_solve: lines 686-698 not ported (not run in the BOMEX reference)");
        }
      }
    } }
    { const int _e34 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e34; ++i_ice) {
      if ((nc(i_ice) > 0)) {
        if (moist_proc_diags.diags_cond(i_ice).pt->dq_frzmlt.flag) {
          throw std::runtime_error("phase_change_solve: lines 711-725 not ported (not run in the BOMEX reference)");
        }
        i_liq = cond_params(i_ice).pt->i_cond_frzmlt;
        if (moist_proc_diags.diags_cond(i_liq).pt->dq_frzmlt.flag) {
          throw std::runtime_error("phase_change_solve: lines 735-749 not ported (not run in the BOMEX reference)");
        }
      }
    } }
    { const int _e35 = n_cond_species;
    for (i_cond = 1; i_cond <= _e35; ++i_cond) {
      if ((nc(i_cond) > 0)) {
        if (moist_proc_diags.diags_cond(i_cond).pt->cond_temp.flag) {
          throw std::runtime_error("phase_change_solve: lines 763-789 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string("End of phase_change_solve call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))));
    field_name = "temperature";
    check_bad_values_cmpr(cmpr, k, ptr(temperature), std::string(where_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
    field_name = "q_vap";
    check_bad_values_cmpr(cmpr, k, ptr(q_vap), std::string(where_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
    { const int _e36 = n_cond_species;
    for (i_cond = 1; i_cond <= _e36; ++i_cond) {
      field_name = (std::string("q_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &q_cond(1, i_cond), std::string(where_string), std::string(field_name), &field_min(((i_qc_first - 1) + i_cond)), cm_tmp((field_max(((i_qc_first - 1) + i_cond)) * 100.0f)), nullptr);
    } }
    { const int _e37 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e37; ++i_ice) {
      field_name = (std::string("dq_melt_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_ice).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &dq_melt(1, i_ice), std::string(where_string), std::string(field_name), cm_tmp(zero), nullptr, nullptr);
    } }
    { const int _e38 = n_cond_species;
    for (i_cond = 1; i_cond <= _e38; ++i_cond) {
      field_name = (std::string("dq_cond_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
      check_bad_values_cmpr(cmpr, k, &dq_cond(1, i_cond), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
    } }
    { const int _e39 = n_cond_species;
    for (i_cond = 1; i_cond <= _e39; ++i_cond) {
      { const int _e40 = n_coefs;
      for (i_coef = 1; i_coef <= _e40; ++i_coef) {
        field_name = (std::string((std::string((std::string("coefs_cond_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))))) + std::string("_c"))) + std::string(ftrim(std::string(fadjustl(std::string(field_name))))));
        check_bad_values_cmpr(cmpr, k, &coefs_cond(1, i_coef, i_cond), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    } }
    { const int _e41 = n_cond_species;
    for (i_ice = (n_cond_species_liq + 1); i_ice <= _e41; ++i_ice) {
      { const int _e42 = n_coefs;
      for (i_coef = 1; i_coef <= _e42; ++i_coef) {
        field_name = (std::string((std::string((std::string("coefs_melt_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_ice).pt->cond_name))))))) + std::string("_c"))) + std::string(ftrim(std::string(fadjustl(std::string(field_name))))));
        check_bad_values_cmpr(cmpr, k, &coefs_melt(1, i_coef, i_ice), std::string(where_string), std::string(field_name), nullptr, nullptr, nullptr);
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
