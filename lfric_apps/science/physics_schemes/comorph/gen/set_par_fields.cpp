// set_par_fields (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_par_fields.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"

namespace lfric::physics::cm {

// set_par_fields (set_par_fields.f90 lines 32-252)
void set_par_fields(int n_points, int n_points_super, int n_fields_tot, cmpr_type& cmpr_init, int k, lg l_tracer, lg l_down, int i_type, float* fields_k_p, float* frac_r_k_p, float* par_radius_amp_p, float* turb_pert_k_p, float* turb_len_k_p, float* par_gen_par_p, float* par_gen_mean_p, float* par_gen_core_p, float* rhpert_t_p, float* frac_r_t_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::par_gen_core_fac;
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::l_par_core;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using comorph_constants_mod::par_gen_rhpert;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_tracers;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::field_names;
  using subregion_mod::n_regions;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_radius;
  using parcel_type_mod::i_edge_virt_temp;
  V2<float> fields_k{fields_k_p, 1, (n_points_super), 1, (n_fields_tot)};
  V2<float> frac_r_k{frac_r_k_p, 1, (n_points), 1, (n_regions)};
  V1<float> par_radius_amp{par_radius_amp_p, 1};
  V2<float> turb_pert_k{turb_pert_k_p, 1, (n_points), i_wind_u, (i_q_vap) - (i_wind_u) + 1};
  V1<float> turb_len_k{turb_len_k_p, 1};
  V2<float> par_gen_par{par_gen_par_p, 1, (n_points), 1, (n_par)};
  V2<float> par_gen_mean{par_gen_mean_p, 1, (n_points), 1, (n_fields_tot)};
  V2<float> par_gen_core{par_gen_core_p, 1, (n_points), 1, (n_fields_tot)};
  V1<float> rhpert_t{rhpert_t_p, 1};
  V2<float> frac_r_t{frac_r_t_p, 1, (n_points), 1, (n_regions)};
  [[maybe_unused]] float factor = uninit_value<float>();
  std::string call_string;
  std::string field_name;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_region = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    par_gen_par(ic, i_radius) = (turb_len_k(ic) * par_radius_amp(ic));
  } }
  calc_virt_temp(n_points, n_points_super, &fields_k(1, i_temperature), &fields_k(1, i_q_vap), &fields_k(1, i_qc_first), &par_gen_par(1, i_edge_virt_temp));
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    rhpert_t(ic) = (par_gen_rhpert / par_gen_core_fac);
  } }
  if ((i_type == 1)) {
    { const int _e3 = n_regions;
    for (i_region = 1; i_region <= _e3; ++i_region) {
      { const int _e4 = n_points;
      for (ic = 1; ic <= _e4; ++ic) {
        frac_r_t(ic, i_region) = frac_r_k(ic, i_region);
      } }
    } }
  } else {
    throw std::runtime_error("set_par_fields: lines 152-156 not ported (not run in the BOMEX reference)");
  }
  if (l_down) {
    factor = (-one);
  } else {
    factor = one;
  }
  { const int _e5 = i_wind_w;
  for (i_field = i_wind_u; i_field <= _e5; ++i_field) {
    { const int _e6 = n_points;
    for (ic = 1; ic <= _e6; ++ic) {
      par_gen_mean(ic, i_field) = (fields_k(ic, i_field) + (factor * turb_pert_k(ic, i_field)));
    } }
  } }
  if (l_par_core) {
    factor = (factor * par_gen_core_fac);
    { const int _e7 = i_wind_w;
    for (i_field = i_wind_u; i_field <= _e7; ++i_field) {
      { const int _e8 = n_points;
      for (ic = 1; ic <= _e8; ++ic) {
        par_gen_core(ic, i_field) = (fields_k(ic, i_field) + (factor * turb_pert_k(ic, i_field)));
      } }
    } }
  }
  if ((l_tracer && (n_tracers > 0))) {
    throw std::runtime_error("set_par_fields: lines 193-204 not ported (not run in the BOMEX reference)");
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    if (l_down) {
      call_string = "On output from set_par_fields; dndraft";
    } else {
      call_string = "On output from set_par_fields; updraft";
    }
    { const int _e9 = i_wind_w;
    for (i_field = i_wind_u; i_field <= _e9; ++i_field) {
      field_name = (std::string("par_gen_mean_") + std::string(ftrim(std::string(fadjustl(std::string(field_names(i_field)))))));
      check_bad_values_cmpr(cmpr_init, k, &par_gen_mean(1, i_field), std::string(call_string), std::string(field_name), &field_min(i_field), &field_max(i_field), nullptr);
      if (l_par_core) {
        field_name = (std::string("par_gen_core_") + std::string(ftrim(std::string(fadjustl(std::string(field_names(i_field)))))));
        check_bad_values_cmpr(cmpr_init, k, &par_gen_core(1, i_field), std::string(call_string), std::string(field_name), &field_min(i_field), &field_max(i_field), nullptr);
      }
    } }
    if ((l_tracer && (n_tracers > 0))) {
      { const int _e10 = i_tracers(n_tracers);
      for (i_field = i_tracers(1); i_field <= _e10; ++i_field) {
        field_name = (std::string("par_gen_mean_") + std::string(ftrim(std::string(fadjustl(std::string(field_names(i_field)))))));
        check_bad_values_cmpr(cmpr_init, k, &par_gen_mean(1, i_field), std::string(call_string), std::string(field_name), &field_min(i_field), &field_max(i_field), nullptr);
        if (l_par_core) {
          field_name = (std::string("par_gen_core_") + std::string(ftrim(std::string(fadjustl(std::string(field_names(i_field)))))));
          check_bad_values_cmpr(cmpr_init, k, &par_gen_core(1, i_field), std::string(call_string), std::string(field_name), &field_min(i_field), &field_max(i_field), nullptr);
        }
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
