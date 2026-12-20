// fields_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"
#include "science/physics_schemes/comorph/gen/dry_adiabat.hpp"

namespace lfric::physics::cm {

// fields_nullify (fields_type_mod.f90 lines 381-407)
void fields_nullify(fields_type& fields) {
  [[maybe_unused]] int i_tracer = uninit_value<int>();
  fields.wind_u = decltype(fields.wind_u){};
  fields.wind_v = decltype(fields.wind_v){};
  fields.wind_w = decltype(fields.wind_w){};
  fields.temperature = decltype(fields.temperature){};
  fields.q_vap = decltype(fields.q_vap){};
  fields.q_cl = decltype(fields.q_cl){};
  fields.q_rain = decltype(fields.q_rain){};
  fields.q_cf = decltype(fields.q_cf){};
  fields.q_snow = decltype(fields.q_snow){};
  fields.q_graup = decltype(fields.q_graup){};
  fields.cf_liq = decltype(fields.cf_liq){};
  fields.cf_ice = decltype(fields.cf_ice){};
  fields.cf_bulk = decltype(fields.cf_bulk){};
  if (fields.tracers.allocated()) {
    throw std::runtime_error("fields_nullify: lines 401-403 not ported (not run in the BOMEX reference)");
  }
  return;
}

// fields_set_addresses (fields_type_mod.f90 lines 179-373)
void fields_set_addresses() {
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::i_cond_cl;
  using comorph_constants_mod::i_cond_rain;
  using comorph_constants_mod::i_cond_cf;
  using comorph_constants_mod::i_cond_snow;
  using comorph_constants_mod::i_cond_graup;
  using comorph_constants_mod::tracer_positive;
  using comorph_constants_mod::max_float;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::cp_dry;
  using fields_type_mod::l_init_fields_type_mod;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_q_rain;
  using fields_type_mod::i_q_cf;
  using fields_type_mod::i_q_snow;
  using fields_type_mod::i_q_graup;
  using fields_type_mod::i_cf_liq;
  using fields_type_mod::i_cf_ice;
  using fields_type_mod::i_cf_bulk;
  using fields_type_mod::i_tracers;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using fields_type_mod::i_cf_first;
  using fields_type_mod::i_cf_last;
  using fields_type_mod::dummy_full;
  using fields_type_mod::field_names;
  using fields_type_mod::field_positive;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::field_min_cons;
  using fields_type_mod::field_max_cons;
  std::string tr_num;
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  l_init_fields_type_mod = true;
  i_wind_u = 1;
  i_wind_v = 2;
  i_wind_w = 3;
  i_temperature = 4;
  i_q_vap = 5;
  n_fields = 5;
  i_q_cl = (n_fields + i_cond_cl);
  if (l_cv_rain) i_q_rain = (n_fields + i_cond_rain);
  if (l_cv_cf) i_q_cf = (n_fields + i_cond_cf);
  if (l_cv_snow) i_q_snow = (n_fields + i_cond_snow);
  if (l_cv_graup) i_q_graup = (n_fields + i_cond_graup);
  n_fields = (n_fields + n_cond_species);
  i_qc_first = i_q_cl;
  i_qc_last = ((i_qc_first + n_cond_species) - 1);
  if (l_cv_cloudfrac) {
    i_cf_liq = (n_fields + 1);
    i_cf_ice = (n_fields + 2);
    i_cf_bulk = (n_fields + 3);
    n_fields = (n_fields + 3);
  }
  if (l_cv_cloudfrac) {
    i_cf_first = i_cf_liq;
    i_cf_last = n_fields;
  }
  if ((n_tracers > 0)) {
    i_tracers = A1<int>(1, n_tracers);
    { const int _e1 = n_tracers;
    for (i_field = 1; i_field <= _e1; ++i_field) {
      i_tracers(i_field) = (n_fields + i_field);
    } }
  }
  dummy_full = A3<double>(1, 1, 1, 1, k_bot_conv, k_top_conv);
  field_names = A1<std::string>(1, (n_fields + n_tracers));
  field_positive = A1<lg>(1, (n_fields + n_tracers));
  field_min = A1<float>(1, (n_fields + n_tracers));
  field_max = A1<float>(1, (n_fields + n_tracers));
  field_min_cons = A1<float>(1, (n_fields + n_tracers));
  field_max_cons = A1<float>(1, (n_fields + n_tracers));
  field_names(i_wind_u) = "wind_u";
  field_names(i_wind_v) = "wind_v";
  field_names(i_wind_w) = "wind_w";
  field_names(i_temperature) = "temperature";
  field_names(i_q_vap) = "q_vap";
  { const int _e2 = n_cond_species;
  for (i_cond = 1; i_cond <= _e2; ++i_cond) {
    field_names(((i_qc_first + i_cond) - 1)) = (std::string("q_") + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))));
  } }
  if (l_cv_cloudfrac) {
    field_names(i_cf_liq) = "cf_liq";
    field_names(i_cf_ice) = "cf_ice";
    field_names(i_cf_bulk) = "cf_bulk";
  }
  if ((n_tracers > 0)) {
    { const int _e3 = n_tracers;
    for (i_field = 1; i_field <= _e3; ++i_field) {
      field_names(i_tracers(i_field)) = (std::string("tracer_") + std::string(ftrim(std::string(fadjustl(std::string(tr_num))))));
    } }
  }
  { const int _e4 = (n_fields + n_tracers);
  for (i_field = 1; i_field <= _e4; ++i_field) {
    field_positive(i_field) = false;
  } }
  field_positive(i_temperature) = true;
  field_positive(i_q_vap) = true;
  for (int _i5 = i_qc_first; _i5 <= i_qc_last; ++_i5)
    field_positive(_i5) = true;
  if (l_cv_cloudfrac) {
    for (int _i6 = i_cf_liq; _i6 <= i_cf_bulk; ++_i6)
      field_positive(_i6) = true;
  }
  if ((n_tracers > 0)) {
    if (tracer_positive.allocated()) {
      { const int _e7 = n_tracers;
      for (i_field = 1; i_field <= _e7; ++i_field) {
        field_positive(i_tracers(i_field)) = tracer_positive(i_field);
      } }
    }
  }
  { const int _e8 = i_wind_w;
  for (i_field = i_wind_u; i_field <= _e8; ++i_field) {
    field_min(i_field) = (-100.0f);
    field_max(i_field) = 100.0f;
  } }
  field_min(i_temperature) = zero;
  field_max(i_temperature) = 338.15f;
  field_min(i_q_vap) = zero;
  field_max(i_q_vap) = 0.05f;
  { const int _e9 = i_qc_last;
  for (i_field = i_qc_first; i_field <= _e9; ++i_field) {
    field_min(i_field) = zero;
    field_max(i_field) = 0.05f;
  } }
  if (l_cv_cloudfrac) {
    { const int _e10 = i_cf_last;
    for (i_field = i_cf_first; i_field <= _e10; ++i_field) {
      field_min(i_field) = zero;
      field_max(i_field) = one;
    } }
  }
  if ((n_tracers > 0)) {
    { const int _e11 = n_tracers;
    for (i_field = 1; i_field <= _e11; ++i_field) {
      field_min(i_tracers(i_field)) = (-max_float);
      field_max(i_tracers(i_field)) = max_float;
    } }
    if (tracer_positive.allocated()) {
      { const int _e12 = n_tracers;
      for (i_field = 1; i_field <= _e12; ++i_field) {
        if (tracer_positive(i_field)) field_min(i_tracers(i_field)) = zero;
      } }
    }
  }
  { const int _e13 = (n_fields + n_tracers);
  for (i_field = 1; i_field <= _e13; ++i_field) {
    field_min_cons(i_field) = field_min(i_field);
    field_max_cons(i_field) = field_max(i_field);
  } }
  field_min_cons(i_temperature) = (field_min(i_temperature) * cp_dry);
  field_max_cons(i_temperature) = (field_max(i_temperature) * cp_dry);
  if (l_cv_cloudfrac) {
    { const int _e14 = i_cf_last;
    for (i_field = i_cf_first; i_field <= _e14; ++i_field) {
      field_max_cons(i_field) = (field_max(i_field) * field_max(i_temperature));
    } }
  }
  return;
}

// fields_list_make (fields_type_mod.f90 lines 415-527)
void fields_list_make(lg l_tracer, fields_type& fields) {
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_q_rain;
  using fields_type_mod::i_q_cf;
  using fields_type_mod::i_q_snow;
  using fields_type_mod::i_q_graup;
  using fields_type_mod::i_cf_liq;
  using fields_type_mod::i_cf_ice;
  using fields_type_mod::i_cf_bulk;
  using fields_type_mod::dummy_full;
  const std::string routinename = "FIELDS_LIST_MAKE";
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  fields.list = A1<fields_list_type>(1, n_fields_tot);
  fields.list(i_wind_u).pt = fields.wind_u.view();
  fields.list(i_wind_v).pt = fields.wind_v.view();
  fields.list(i_wind_w).pt = fields.wind_w.view();
  fields.list(i_temperature).pt = fields.temperature.view();
  fields.list(i_q_vap).pt = fields.q_vap.view();
  fields.list(i_q_cl).pt = fields.q_cl.view();
  if (l_cv_rain) {
    fields.list(i_q_rain).pt = fields.q_rain.view();
  } else {
    fields.q_rain = dummy_full.view();
  }
  if (l_cv_cf) {
    fields.list(i_q_cf).pt = fields.q_cf.view();
  } else {
    fields.q_cf = dummy_full.view();
  }
  if (l_cv_snow) {
    fields.list(i_q_snow).pt = fields.q_snow.view();
  } else {
    fields.q_snow = dummy_full.view();
  }
  if (l_cv_graup) {
    fields.list(i_q_graup).pt = fields.q_graup.view();
  } else {
    fields.q_graup = dummy_full.view();
  }
  if (l_cv_cloudfrac) {
    fields.list(i_cf_liq).pt = fields.cf_liq.view();
    fields.list(i_cf_ice).pt = fields.cf_ice.view();
    fields.list(i_cf_bulk).pt = fields.cf_bulk.view();
  } else {
    fields.cf_liq = dummy_full.view();
    fields.cf_ice = dummy_full.view();
    fields.cf_bulk = dummy_full.view();
  }
  if ((l_tracer && (n_tracers > 0))) {
    throw std::runtime_error("fields_list_make: lines 497-500 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = n_fields_tot;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    if ((!(fields.list(i_field).pt.p != nullptr))) {
      throw std::runtime_error("fields_list_make: lines 507-510 not ported (not run in the BOMEX reference)");
    } else {
      for (int _i2 = 1; _i2 <= 3; ++_i2)
        lb(_i2) = fields.list(i_field).pt.lb(_i2 - (1) + 1);
      for (int _i3 = 1; _i3 <= 3; ++_i3)
        ub(_i3) = fields.list(i_field).pt.ub(_i3 - (1) + 1);
      if ((!(((((((lb(1) <= 1) && (ub(1) >= nx_full)) && (lb(2) <= 1)) && (ub(2) >= ny_full)) && (lb(3) <= k_bot_conv)) && (ub(3) >= k_top_conv))))) {
        throw std::runtime_error("fields_list_make: lines 517-520 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  return;
}

// fields_list_clear (fields_type_mod.f90 lines 533-550)
void fields_list_clear(fields_type& fields) {
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = fields.list.size();
  for (i_field = 1; i_field <= _e1; ++i_field) {
    fields.list(i_field).pt = decltype(fields.list(i_field).pt){};
  } }
  fields.list = decltype(fields.list)();
  return;
}

// fields_k_conserved_vars (fields_type_mod.f90 lines 557-714)
void fields_k_conserved_vars(int n_points, int n_points_super, int n_fields_tot, lg l_reverse, float* fields_k_super_p) {
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::one;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_cf_first;
  using fields_type_mod::i_cf_last;
  V2<float> fields_k_super{fields_k_super_p, 1, (n_points_super), 1, (n_fields_tot)};
  [[maybe_unused]] A1<float> factor(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  calc_q_tot(n_points, n_points_super, &fields_k_super(1, i_q_vap), &fields_k_super(1, i_qc_first), ptr(factor));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    factor(ic) = (one + factor(ic));
  } }
  if (l_reverse) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      factor(ic) = (one / factor(ic));
    } }
  }
  { const int _e3 = i_wind_w;
  for (i_field = i_wind_u; i_field <= _e3; ++i_field) {
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) * factor(ic));
    } }
  } }
  if (l_reverse) {
    set_cp_tot(n_points, n_points_super, &fields_k_super(1, i_q_vap), &fields_k_super(1, i_qc_first), ptr(factor));
    { const int _e5 = n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      fields_k_super(ic, i_temperature) = (fields_k_super(ic, i_temperature) / factor(ic));
    } }
    if (l_cv_cloudfrac) {
      calc_virt_temp_dry(n_points, &fields_k_super(1, i_temperature), &fields_k_super(1, i_q_vap), ptr(factor));
      { const int _e6 = n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        factor(ic) = (one / factor(ic));
      } }
      { const int _e7 = i_cf_last;
      for (i_field = i_cf_first; i_field <= _e7; ++i_field) {
        { const int _e8 = n_points;
        for (ic = 1; ic <= _e8; ++ic) {
          fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) * factor(ic));
        } }
      } }
    }
  } else {
    if (l_cv_cloudfrac) {
      calc_virt_temp_dry(n_points, &fields_k_super(1, i_temperature), &fields_k_super(1, i_q_vap), ptr(factor));
      { const int _e9 = i_cf_last;
      for (i_field = i_cf_first; i_field <= _e9; ++i_field) {
        { const int _e10 = n_points;
        for (ic = 1; ic <= _e10; ++ic) {
          fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) * factor(ic));
        } }
      } }
    }
    set_cp_tot(n_points, n_points_super, &fields_k_super(1, i_q_vap), &fields_k_super(1, i_qc_first), ptr(factor));
    { const int _e11 = n_points;
    for (ic = 1; ic <= _e11; ++ic) {
      fields_k_super(ic, i_temperature) = (fields_k_super(ic, i_temperature) * factor(ic));
    } }
  }
  return;
}

// fields_k_pressure_adjust (fields_type_mod.f90 lines 720-791)
void fields_k_pressure_adjust(int n_points, int n_points_fields, int n_fields_tot, float* pressure_1_p, float* pressure_2_p, float* fields_k_super_p) {
  using comorph_constants_mod::l_cv_cloudfrac;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_cf_first;
  using fields_type_mod::i_cf_last;
  V1<float> pressure_1{pressure_1_p, 1};
  V1<float> pressure_2{pressure_2_p, 1};
  V2<float> fields_k_super{fields_k_super_p, 1, (n_points_fields), 1, (n_fields_tot)};
  [[maybe_unused]] A1<float> factor(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  if (l_cv_cloudfrac) {
    calc_virt_temp_dry(n_points, &fields_k_super(1, i_temperature), &fields_k_super(1, i_q_vap), ptr(factor));
    { const int _e1 = i_cf_last;
    for (i_field = i_cf_first; i_field <= _e1; ++i_field) {
      { const int _e2 = n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) / factor(ic));
      } }
    } }
  }
  dry_adiabat(n_points, n_points_fields, ptr(pressure_1), ptr(pressure_2), &fields_k_super(1, i_q_vap), &fields_k_super(1, i_qc_first), &fields_k_super(1, i_temperature));
  if (l_cv_cloudfrac) {
    calc_virt_temp_dry(n_points, &fields_k_super(1, i_temperature), &fields_k_super(1, i_q_vap), ptr(factor));
    { const int _e3 = i_cf_last;
    for (i_field = i_cf_first; i_field <= _e3; ++i_field) {
      { const int _e4 = n_points;
      for (ic = 1; ic <= _e4; ++ic) {
        fields_k_super(ic, i_field) = (fields_k_super(ic, i_field) * factor(ic));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
