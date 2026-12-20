// calc_env_regions (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_env_regions.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"
#include "science/physics_schemes/comorph/gen/set_dqsatdt.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/calc_env_region_tq_nb.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"

namespace lfric::physics::cm {

// calc_env_regions (calc_env_regions.f90 lines 47-490)
void calc_env_regions(int n_points, int n_points_super, cmpr_type& cmpr, int k, std::string call_string, float* pressure_p, float* cloudfracs_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* frac_r_p, float* temperature_r_p, float* q_vap_r_p, float* q_cond_loc_p, genesis_diags_type& genesis_diags, float* diags_super_p, float* delta_temp_neut_p, float* delta_qvap_neut_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::i_sg_homog;
  using comorph_constants_mod::i_sg_frac_liq;
  using comorph_constants_mod::i_sg_frac_ice;
  using comorph_constants_mod::i_sg_frac_prec;
  using comorph_constants_mod::par_gen_rhpert;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using subregion_mod::n_regions;
  using subregion_mod::i_dry;
  using subregion_mod::i_liq;
  using subregion_mod::i_mph;
  using subregion_mod::i_icr;
  using subregion_mod::region_names;
  using cloudfracs_type_mod::n_cloudfracs;
  using cloudfracs_type_mod::i_frac_liq;
  using cloudfracs_type_mod::i_frac_ice;
  using cloudfracs_type_mod::i_frac_bulk;
  using cloudfracs_type_mod::i_frac_precip;
  using fields_type_mod::field_names;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  V1<float> pressure{pressure_p, 1};
  V2<float> cloudfracs{cloudfracs_p, 1, (n_points_super), 1, (n_cloudfracs)};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V2<float> frac_r{frac_r_p, 1, (n_points), 1, (n_regions)};
  V2<float> temperature_r{temperature_r_p, 1, (n_points), 1, (n_regions)};
  V2<float> q_vap_r{q_vap_r_p, 1, (n_points), 1, (n_regions)};
  V2<float> q_cond_loc{q_cond_loc_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> diags_super{diags_super_p, 1, (n_points_super), 1, (genesis_diags.n_diags)};
  V1<float> delta_temp_neut{delta_temp_neut_p, 1};
  V1<float> delta_qvap_neut{delta_qvap_neut_p, 1};
  const lg l_conserved_form_false = false;
  [[maybe_unused]] A1<float> qsat_liq(1, n_points);
  [[maybe_unused]] A1<float> dqsatdt_liq(1, n_points);
  [[maybe_unused]] A1<float> qsat_ice(1, n_points);
  [[maybe_unused]] A1<float> dqsatdt_ice(1, n_points);
  [[maybe_unused]] A1<float> virt_temp(1, n_points);
  [[maybe_unused]] A1<float> dtv_dt(1, n_points);
  [[maybe_unused]] A1<float> dtv_dqv(1, n_points);
  [[maybe_unused]] A1<float> dtv_dqc(1, n_points);
  [[maybe_unused]] A1<float> qc_tot(1, n_points);
  [[maybe_unused]] float tmp = uninit_value<float>();
  [[maybe_unused]] A2<float> fields_reg;
  [[maybe_unused]] A1<float> virt_temp_cmpr(1, n_points);
  [[maybe_unused]] A1<float> pressure_cmpr(1, n_points);
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  std::string where_string;
  std::string field_name;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
  [[maybe_unused]] int i_req = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  set_qsat_liq(n_points, ptr(temperature), ptr(pressure), ptr(qsat_liq));
  set_dqsatdt_liq(n_points, ptr(temperature), ptr(qsat_liq), ptr(dqsatdt_liq));
  if ([&]() { for (int _i1 = 1; _i1 <= n_points; ++_i1) if ((temperature(_i1) < melt_temp)) return true; return false; }()) {
    set_qsat_ice(n_points, ptr(temperature), ptr(pressure), ptr(qsat_ice));
    set_dqsatdt_ice(n_points, ptr(temperature), ptr(qsat_ice), ptr(dqsatdt_ice));
  }
  calc_virt_temp(n_points, n_points_super, ptr(temperature), ptr(q_vap), ptr(q_cond), ptr(virt_temp));
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    qc_tot(ic) = zero;
  } }
  { const int _e3 = n_cond_species;
  for (i_cond = 1; i_cond <= _e3; ++i_cond) {
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      qc_tot(ic) = (qc_tot(ic) + q_cond(ic, i_cond));
    } }
  } }
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    tmp = ((one + q_vap(ic)) + qc_tot(ic));
    dtv_dt(ic) = (virt_temp(ic) / temperature(ic));
    dtv_dqv(ic) = ((((((r_vap / r_dry)) * temperature(ic)) - virt_temp(ic))) / tmp);
    dtv_dqc(ic) = (-(virt_temp(ic) / tmp));
  } }
  { const int _e6 = n_points;
  for (ic = 1; ic <= _e6; ++ic) {
    frac_r(ic, i_mph) = fmax2((fmin2(cloudfracs(ic, i_frac_liq), cloudfracs(ic, i_frac_ice)) - ((cloudfracs(ic, i_frac_bulk) - fmax2(cloudfracs(ic, i_frac_liq), cloudfracs(ic, i_frac_ice))))), zero);
    frac_r(ic, i_liq) = (cloudfracs(ic, i_frac_liq) - frac_r(ic, i_mph));
    frac_r(ic, i_icr) = fmax2((cloudfracs(ic, i_frac_ice) - frac_r(ic, i_mph)), (cloudfracs(ic, i_frac_precip) - cloudfracs(ic, i_frac_liq)));
    frac_r(ic, i_dry) = (one - (((frac_r(ic, i_liq) + frac_r(ic, i_mph)) + frac_r(ic, i_icr))));
  } }
  { const int _e7 = n_points;
  for (ic = 1; ic <= _e7; ++ic) {
    if ((!(((cloudfracs(ic, i_frac_bulk) < one) && (cloudfracs(ic, i_frac_precip) < one))))) {
      frac_r(ic, i_dry) = zero;
    }
  } }
  { const int _e8 = n_cond_species;
  for (i_cond = 1; i_cond <= _e8; ++i_cond) {
    { const auto _c9 = cond_params(i_cond).pt->i_sg;
    if (_c9 == i_sg_homog) {
      throw std::runtime_error("calc_env_regions: lines 292-295 not ported (not run in the BOMEX reference)");
    }
    else if (_c9 == i_sg_frac_liq) {
      { const int _e10 = n_points;
      for (ic = 1; ic <= _e10; ++ic) {
        q_cond_loc(ic, i_cond) = (q_cond(ic, i_cond) / fmax2((frac_r(ic, i_liq) + frac_r(ic, i_mph)), sqrt_min_float));
      } }
    }
    else if (_c9 == i_sg_frac_ice) {
      { const int _e11 = n_points;
      for (ic = 1; ic <= _e11; ++ic) {
        q_cond_loc(ic, i_cond) = (q_cond(ic, i_cond) / fmax2((frac_r(ic, i_mph) + frac_r(ic, i_icr)), sqrt_min_float));
      } }
    }
    else if (_c9 == i_sg_frac_prec) {
      { const int _e12 = n_points;
      for (ic = 1; ic <= _e12; ++ic) {
        q_cond_loc(ic, i_cond) = (q_cond(ic, i_cond) / fmax2(((frac_r(ic, i_liq) + frac_r(ic, i_mph)) + frac_r(ic, i_icr)), sqrt_min_float));
      } }
    }
    }
  } }
  { const int _e13 = n_regions;
  for (i_region = 1; i_region <= _e13; ++i_region) {
    { const int _e14 = n_points;
    for (ic = 1; ic <= _e14; ++ic) {
      temperature_r(ic, i_region) = temperature(ic);
      q_vap_r(ic, i_region) = q_vap(ic);
    } }
  } }
  calc_env_region_tq_nb(n_points, n_points_super, ptr(temperature), ptr(q_vap), ptr(cloudfracs), ptr(qc_tot), ptr(q_cond_loc), ptr(qsat_liq), ptr(dqsatdt_liq), ptr(qsat_ice), ptr(dqsatdt_ice), ptr(dtv_dt), ptr(dtv_dqv), ptr(dtv_dqc), ptr(frac_r), ptr(temperature_r), ptr(q_vap_r));
  { const int _e15 = n_points;
  for (ic = 1; ic <= _e15; ++ic) {
    delta_qvap_neut(ic) = ((q_vap(ic) * par_gen_rhpert) / ((one + (((((dtv_dqv(ic) / dtv_dt(ic))) * dqsatdt_liq(ic)) * ((q_vap(ic) / qsat_liq(ic)))) * ((one + par_gen_rhpert))))));
    delta_temp_neut(ic) = (-(delta_qvap_neut(ic) * ((dtv_dqv(ic) / dtv_dt(ic)))));
  } }
  { const int _e16 = n_regions;
  for (i_region = 1; i_region <= _e16; ++i_region) {
    if ((genesis_diags.subregion_diags(i_region).n_diags > 0)) {
      throw std::runtime_error("calc_env_regions: lines 386-447 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    where_string = (std::string("calc_env_regions call for ") + std::string(ftrim(std::string(fadjustl(std::string(call_string))))));
    { const int _e17 = n_regions;
    for (i_region = 1; i_region <= _e17; ++i_region) {
      field_name = (std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))) + std::string("_frac"));
      check_bad_values_cmpr(cmpr, k, &frac_r(1, i_region), std::string(where_string), std::string(field_name), cm_tmp(zero), cm_tmp(one), nullptr);
      field_name = (std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))) + std::string("_temperature"));
      check_bad_values_cmpr(cmpr, k, &temperature_r(1, i_region), std::string(where_string), std::string(field_name), &field_min(i_temperature), &field_max(i_temperature), nullptr);
      field_name = (std::string(ftrim(std::string(fadjustl(std::string(region_names(i_region)))))) + std::string("_q_vap"));
      check_bad_values_cmpr(cmpr, k, &q_vap_r(1, i_region), std::string(where_string), std::string(field_name), &field_min(i_q_vap), &field_max(i_q_vap), nullptr);
    } }
    { const int _e18 = n_cond_species;
    for (i_cond = 1; i_cond <= _e18; ++i_cond) {
      field_name = (std::string("loc_") + std::string(ftrim(std::string(fadjustl(std::string(field_names(((i_qc_first - 1) + i_cond))))))));
      check_bad_values_cmpr(cmpr, k, &q_cond_loc(1, i_cond), std::string(where_string), std::string(field_name), &field_min(((i_qc_first - 1) + i_cond)), &field_max(((i_qc_first - 1) + i_cond)), nullptr);
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
