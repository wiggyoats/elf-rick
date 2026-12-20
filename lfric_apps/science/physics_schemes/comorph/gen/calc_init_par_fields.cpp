// calc_init_par_fields (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_init_par_fields.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"

namespace lfric::physics::cm {

// calc_init_par_fields (calc_init_par_fields.f90 lines 29-231)
void calc_init_par_fields(int n_points, int nc2, int* index_ic2_p, lg l_down, int i_region, float* pressure_k_p, float* cf_liq_p, float* turb_tl_p, float* turb_qt_p, float* delta_temp_neut_p, float* delta_qvap_neut_p, float* rhpert_t_p, float* fields_par_p, float* pert_tl_p, float* pert_qt_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_delta;
  using comorph_constants_mod::l_turb_par_gen;
  using comorph_constants_mod::par_gen_core_fac;
  using comorph_constants_mod::par_gen_rhpert;
  using subregion_mod::i_liq;
  using subregion_mod::i_mph;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  V1<int> index_ic2{index_ic2_p, 1};
  V1<float> pressure_k{pressure_k_p, 1};
  V1<float> cf_liq{cf_liq_p, 1};
  V1<float> turb_tl{turb_tl_p, 1};
  V1<float> turb_qt{turb_qt_p, 1};
  V1<float> delta_temp_neut{delta_temp_neut_p, 1};
  V1<float> delta_qvap_neut{delta_qvap_neut_p, 1};
  V1<float> rhpert_t{rhpert_t_p, 1};
  V2<float> fields_par{fields_par_p, 1, (n_points), i_temperature, (n_fields) - (i_temperature) + 1};
  V1<float> pert_tl{pert_tl_p, 1};
  V1<float> pert_qt{pert_qt_p, 1};
  [[maybe_unused]] A1<float> rh_par(1, nc2);
  [[maybe_unused]] A1<float> rh_par_pert(1, nc2);
  [[maybe_unused]] A1<float> temperature(1, nc2);
  [[maybe_unused]] A1<float> q_vap(1, nc2);
  [[maybe_unused]] A1<float> factor(1, nc2);
  [[maybe_unused]] float fac_core = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  if (l_turb_par_gen) {
    if (l_down) {
      { const int _e1 = nc2;
      for (ic2 = 1; ic2 <= _e1; ++ic2) {
        ic = index_ic2(ic2);
        pert_tl(ic2) = (-turb_tl(ic));
        pert_qt(ic2) = (-turb_qt(ic));
      } }
    } else {
      { const int _e2 = nc2;
      for (ic2 = 1; ic2 <= _e2; ++ic2) {
        ic = index_ic2(ic2);
        pert_tl(ic2) = turb_tl(ic);
        pert_qt(ic2) = turb_qt(ic);
      } }
    }
    if (((i_region == i_liq) || (i_region == i_mph))) {
      { const int _e3 = nc2;
      for (ic2 = 1; ic2 <= _e3; ++ic2) {
        ic = index_ic2(ic2);
        pert_tl(ic2) = ((pert_tl(ic2) * cf_liq(ic)) * cf_liq(ic));
        pert_qt(ic2) = ((pert_qt(ic2) * cf_liq(ic)) * cf_liq(ic));
      } }
    } else {
      { const int _e4 = nc2;
      for (ic2 = 1; ic2 <= _e4; ++ic2) {
        ic = index_ic2(ic2);
        pert_tl(ic2) = ((pert_tl(ic2) * ((one - cf_liq(ic)))) * ((one - cf_liq(ic))));
        pert_qt(ic2) = ((pert_qt(ic2) * ((one - cf_liq(ic)))) * ((one - cf_liq(ic))));
      } }
    }
  } else {
    { const int _e5 = nc2;
    for (ic2 = 1; ic2 <= _e5; ++ic2) {
      pert_tl(ic2) = zero;
      pert_qt(ic2) = zero;
    } }
  }
  if ((par_gen_rhpert > zero)) {
    { const int _e6 = nc2;
    for (ic2 = 1; ic2 <= _e6; ++ic2) {
      ic = index_ic2(ic2);
      factor(ic2) = (rhpert_t(ic) / par_gen_rhpert);
    } }
    set_qsat_liq(nc2, &fields_par(1, i_temperature), ptr(pressure_k), ptr(rh_par));
    { const int _e7 = nc2;
    for (ic2 = 1; ic2 <= _e7; ++ic2) {
      rh_par(ic2) = (fields_par(ic2, i_q_vap) / rh_par(ic2));
    } }
    { const int _e8 = nc2;
    for (ic2 = 1; ic2 <= _e8; ++ic2) {
      ic = index_ic2(ic2);
      fac_core = (factor(ic2) * par_gen_core_fac);
      temperature(ic2) = (fields_par(ic2, i_temperature) + (delta_temp_neut(ic) * fac_core));
      q_vap(ic2) = (fields_par(ic2, i_q_vap) + (delta_qvap_neut(ic) * fac_core));
    } }
    set_qsat_liq(nc2, ptr(temperature), ptr(pressure_k), ptr(rh_par_pert));
    { const int _e9 = nc2;
    for (ic2 = 1; ic2 <= _e9; ++ic2) {
      rh_par_pert(ic2) = (q_vap(ic2) / rh_par_pert(ic2));
    } }
    { const int _e10 = nc2;
    for (ic2 = 1; ic2 <= _e10; ++ic2) {
      if ((rh_par(ic2) >= one)) {
        factor(ic2) = zero;
      } else if ((rh_par_pert(ic2) > one)) {
        factor(ic2) = ((factor(ic2) * ((one - rh_par(ic2)))) / ((rh_par_pert(ic2) - rh_par(ic2))));
      }
    } }
    { const int _e11 = nc2;
    for (ic2 = 1; ic2 <= _e11; ++ic2) {
      ic = index_ic2(ic2);
      pert_tl(ic2) = (pert_tl(ic2) + (delta_temp_neut(ic) * factor(ic2)));
      pert_qt(ic2) = (pert_qt(ic2) + (delta_qvap_neut(ic) * factor(ic2)));
    } }
  }
  { const int _e12 = nc2;
  for (ic2 = 1; ic2 <= _e12; ++ic2) {
    factor(ic2) = ((fields_par(ic2, i_q_vap) * ((one - sqrt_min_delta))) / par_gen_core_fac);
  } }
  { const int _e13 = nc2;
  for (ic2 = 1; ic2 <= _e13; ++ic2) {
    if ((std::abs(pert_qt(ic2)) > factor(ic2))) {
      pert_qt(ic2) = fsign(factor(ic2), pert_qt(ic2));
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
