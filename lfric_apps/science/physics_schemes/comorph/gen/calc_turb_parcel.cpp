// calc_turb_parcel (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_turb_parcel.hpp"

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
#include "science/physics_schemes/comorph/modules/turb_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_turb_perts.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_fields_next.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"

namespace lfric::physics::cm {

// calc_turb_parcel (calc_turb_parcel.f90 lines 30-279)
void calc_turb_parcel(int n_points, int n_points_super, cmpr_type& cmpr_init, int k, float* grid_km1_p, float* grid_kmh_p, float* grid_k_p, float* grid_kph_p, float* grid_kp1_p, float* fields_km1_p, float* fields_k_p, float* fields_kp1_p, float* turb_kmh_p, float* turb_kph_p, float* turb_pert_k_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::l_turb_par_gen;
  using comorph_constants_mod::par_gen_qpert;
  using comorph_constants_mod::i_check_bad_values_cmpr;
  using comorph_constants_mod::i_check_bad_none;
  using grid_type_mod::n_grid;
  using grid_type_mod::i_height;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_qc_last;
  using fields_type_mod::field_names;
  using turb_type_mod::n_turb;
  using lat_heat_mod::i_phase_change_evp;
  V2<float> grid_km1{grid_km1_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kmh{grid_kmh_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_k{grid_k_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kph{grid_kph_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> grid_kp1{grid_kp1_p, 1, (n_points_super), 1, (n_grid)};
  V2<float> fields_km1{fields_km1_p, 1, (n_points_super), i_wind_u, (i_qc_last) - (i_wind_u) + 1};
  V2<float> fields_k{fields_k_p, 1, (n_points_super), i_wind_u, (i_qc_last) - (i_wind_u) + 1};
  V2<float> fields_kp1{fields_kp1_p, 1, (n_points_super), i_wind_u, (i_qc_last) - (i_wind_u) + 1};
  V2<float> turb_kmh{turb_kmh_p, 1, (n_points_super), 1, (n_turb)};
  V2<float> turb_kph{turb_kph_p, 1, (n_points_super), 1, (n_turb)};
  V2<float> turb_pert_k{turb_pert_k_p, 1, (n_points), i_wind_u, (i_q_vap) - (i_wind_u) + 1};
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> tl_k(1, n_points);
  [[maybe_unused]] A1<float> qt_k(1, n_points);
  [[maybe_unused]] A1<float> tl_kph(1, n_points);
  [[maybe_unused]] A1<float> qt_kph(1, n_points);
  [[maybe_unused]] A2<float> winds_kph(1, n_points, i_wind_u, i_wind_w);
  [[maybe_unused]] A1<float> tl_kmh(1, n_points);
  [[maybe_unused]] A1<float> qt_kmh(1, n_points);
  [[maybe_unused]] A2<float> winds_kmh(1, n_points, i_wind_u, i_wind_w);
  [[maybe_unused]] A2<float> turb_pert_kph(1, n_points, i_wind_u, i_q_vap);
  [[maybe_unused]] A2<float> turb_pert_kmh(1, n_points, i_wind_u, i_q_vap);
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] float diffm = uninit_value<float>();
  [[maybe_unused]] float diffp = uninit_value<float>();
  std::string call_string;
  std::string field_name;
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  if (l_turb_par_gen) {
    calc_turb_perts(n_points, n_points_super, ptr(turb_kph), ptr(turb_pert_kph));
    calc_turb_perts(n_points, n_points_super, ptr(turb_kmh), ptr(turb_pert_kmh));
    if (((k > k_bot_conv) && (k < k_top_conv))) {
      { const int _e1 = n_points;
      for (ic = 1; ic <= _e1; ++ic) {
        tl_k(ic) = fields_k(ic, i_temperature);
        qt_k(ic) = (fields_k(ic, i_q_vap) + fields_k(ic, i_q_cl));
      } }
      set_cp_tot(n_points, n_points_super, &fields_k(1, i_q_vap), &fields_k(1, i_qc_first), ptr(cp_tot));
      lat_heat_incr(n_points, n_points, i_phase_change_evp, ptr(cp_tot), ptr(tl_k), nullptr, nullptr, &fields_k(1, i_q_cl));
      calc_fields_next(n_points, n_points_super, ptr(grid_k), ptr(grid_kph), ptr(grid_kp1), ptr(fields_k), ptr(fields_kp1), ptr(tl_k), ptr(qt_k), ptr(tl_kph), ptr(qt_kph), ptr(winds_kph));
      calc_fields_next(n_points, n_points_super, ptr(grid_k), ptr(grid_kmh), ptr(grid_km1), ptr(fields_k), ptr(fields_km1), ptr(tl_k), ptr(qt_k), ptr(tl_kmh), ptr(qt_kmh), ptr(winds_kmh));
      { const int _e2 = n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        diffm = fmax2(std::abs((tl_k(ic) - tl_kmh(ic))), min_float);
        diffp = fmax2(std::abs((tl_kph(ic) - tl_k(ic))), min_float);
        interp = (diffm / ((diffm + diffp)));
        turb_pert_k(ic, i_temperature) = ((((one - interp)) * turb_pert_kmh(ic, i_temperature)) + (interp * turb_pert_kph(ic, i_temperature)));
        diffm = fmax2(std::abs((qt_k(ic) - qt_kmh(ic))), min_float);
        diffp = fmax2(std::abs((qt_kph(ic) - qt_k(ic))), min_float);
        interp = (diffm / ((diffm + diffp)));
        turb_pert_k(ic, i_q_vap) = ((((one - interp)) * turb_pert_kmh(ic, i_q_vap)) + (interp * turb_pert_kph(ic, i_q_vap)));
      } }
      { const int _e3 = i_wind_v;
      for (i_field = i_wind_u; i_field <= _e3; ++i_field) {
        { const int _e4 = n_points;
        for (ic = 1; ic <= _e4; ++ic) {
          diffm = fmax2(std::abs((fields_k(ic, i_field) - winds_kmh(ic, i_field))), min_float);
          diffp = fmax2(std::abs((winds_kph(ic, i_field) - fields_k(ic, i_field))), min_float);
          interp = (diffm / ((diffm + diffp)));
          turb_pert_k(ic, i_field) = ((((one - interp)) * turb_pert_kmh(ic, i_field)) + (interp * turb_pert_kph(ic, i_field)));
        } }
      } }
      { const int _e5 = n_points;
      for (ic = 1; ic <= _e5; ++ic) {
        interp = (((grid_k(ic, i_height) - grid_kmh(ic, i_height))) / ((grid_kph(ic, i_height) - grid_kmh(ic, i_height))));
        turb_pert_k(ic, i_wind_w) = ((((one - interp)) * turb_pert_kmh(ic, i_wind_w)) + (interp * turb_pert_kph(ic, i_wind_w)));
      } }
    } else {
      { const int _e6 = i_q_vap;
      for (i_field = i_wind_u; i_field <= _e6; ++i_field) {
        { const int _e7 = n_points;
        for (ic = 1; ic <= _e7; ++ic) {
          interp = (((grid_k(ic, i_height) - grid_kmh(ic, i_height))) / ((grid_kph(ic, i_height) - grid_kmh(ic, i_height))));
          turb_pert_k(ic, i_field) = ((((one - interp)) * turb_pert_kmh(ic, i_field)) + (interp * turb_pert_kph(ic, i_field)));
        } }
      } }
    }
  } else {
    { const int _e8 = i_temperature;
    for (i_field = i_wind_u; i_field <= _e8; ++i_field) {
      { const int _e9 = n_points;
      for (ic = 1; ic <= _e9; ++ic) {
        turb_pert_k(ic, i_field) = zero;
      } }
    } }
    { const int _e10 = n_points;
    for (ic = 1; ic <= _e10; ++ic) {
      turb_pert_k(ic, i_q_vap) = (par_gen_qpert * fields_k(ic, i_q_vap));
    } }
  }
  if ((i_check_bad_values_cmpr > i_check_bad_none)) {
    call_string = "On output from calc_turb_parcel";
    { const int _e11 = i_q_vap;
    for (i_field = i_wind_u; i_field <= _e11; ++i_field) {
      field_name = (std::string("turb_pert_k_") + std::string(ftrim(std::string(fadjustl(std::string(field_names(i_field)))))));
      check_bad_values_cmpr(cmpr_init, k, &turb_pert_k(1, i_field), std::string(call_string), std::string(field_name), nullptr, nullptr, nullptr);
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
