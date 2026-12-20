// add_region_parcel (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/add_region_parcel.hpp"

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

namespace lfric::physics::cm {

// add_region_parcel (add_region_parcel.f90 lines 34-147)
void add_region_parcel(int n_points, int nc, int* index_ic_p, float* init_mass_p, float* fields_par_p, float* pert_tl_p, float* pert_qt_p, float* par_super_p, float* par_mean_p, float* par_core_p) {
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::one;
  using comorph_constants_mod::par_gen_core_fac;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_first;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_massflux_d;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> init_mass{init_mass_p, 1};
  V2<float> fields_par{fields_par_p, 1, (n_points), i_temperature, (n_fields) - (i_temperature) + 1};
  V1<float> pert_tl{pert_tl_p, 1};
  V1<float> pert_qt{pert_qt_p, 1};
  V2<float> par_super{par_super_p, 1, (n_points), 1, (n_par)};
  V2<float> par_mean{par_mean_p, 1, (n_points), 1, (n_fields)};
  V2<float> par_core{par_core_p, 1, (n_points), 1, (n_fields)};
  [[maybe_unused]] A1<float> weight_a(1, nc);
  [[maybe_unused]] A1<float> weight_m(1, nc);
  [[maybe_unused]] float norm = uninit_value<float>();
  [[maybe_unused]] float tmp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = nc;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic(ic2);
    norm = (par_super(ic, i_massflux_d) + init_mass(ic2));
    tmp = (one / fmax2(norm, min_float));
    weight_a(ic2) = (init_mass(ic2) * tmp);
    weight_m(ic2) = (par_super(ic, i_massflux_d) * tmp);
    par_super(ic, i_massflux_d) = norm;
  } }
  { const int _e2 = nc;
  for (ic2 = 1; ic2 <= _e2; ++ic2) {
    ic = index_ic(ic2);
    par_mean(ic, i_temperature) = ((weight_m(ic2) * par_mean(ic, i_temperature)) + (weight_a(ic2) * ((fields_par(ic2, i_temperature) + pert_tl(ic2)))));
    par_mean(ic, i_q_vap) = ((weight_m(ic2) * par_mean(ic, i_q_vap)) + (weight_a(ic2) * ((fields_par(ic2, i_q_vap) + pert_qt(ic2)))));
  } }
  { const int _e3 = n_fields;
  for (i_field = i_qc_first; i_field <= _e3; ++i_field) {
    { const int _e4 = nc;
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic(ic2);
      par_mean(ic, i_field) = ((weight_m(ic2) * par_mean(ic, i_field)) + (weight_a(ic2) * fields_par(ic2, i_field)));
    } }
  } }
  if (l_par_core) {
    { const int _e5 = nc;
    for (ic2 = 1; ic2 <= _e5; ++ic2) {
      ic = index_ic(ic2);
      par_core(ic, i_temperature) = ((weight_m(ic2) * par_core(ic, i_temperature)) + (weight_a(ic2) * ((fields_par(ic2, i_temperature) + (pert_tl(ic2) * par_gen_core_fac)))));
      par_core(ic, i_q_vap) = ((weight_m(ic2) * par_core(ic, i_q_vap)) + (weight_a(ic2) * ((fields_par(ic2, i_q_vap) + (pert_qt(ic2) * par_gen_core_fac)))));
    } }
    { const int _e6 = n_fields;
    for (i_field = i_qc_first; i_field <= _e6; ++i_field) {
      { const int _e7 = nc;
      for (ic2 = 1; ic2 <= _e7; ++ic2) {
        ic = index_ic(ic2);
        par_core(ic, i_field) = ((weight_m(ic2) * par_core(ic, i_field)) + (weight_a(ic2) * fields_par(ic2, i_field)));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
