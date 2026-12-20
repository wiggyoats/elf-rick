// entdet_res_source (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/entdet_res_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"

namespace lfric::physics::cm {

// entdet_res_source (entdet_res_source.f90 lines 30-116)
void entdet_res_source(int n_points, int n_points_entdet_super, int n_points_res_super, int n_fields_tot, lg l_ent, float* entdet_mass_d_p, float* entdet_fields_p, float* res_source_super_p, float* res_source_fields_p) {
  using res_source_type_mod::n_res;
  using res_source_type_mod::i_ent;
  using res_source_type_mod::i_det;
  V1<float> entdet_mass_d{entdet_mass_d_p, 1};
  V2<float> entdet_fields{entdet_fields_p, 1, (n_points_entdet_super), 1, (n_fields_tot)};
  V2<float> res_source_super{res_source_super_p, 1, (n_points_res_super), 1, (n_res)};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res_super), 1, (n_fields_tot)};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  if (l_ent) {
    { const int _e1 = n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      res_source_super(ic, i_ent) = (res_source_super(ic, i_ent) + entdet_mass_d(ic));
    } }
    { const int _e2 = n_fields_tot;
    for (i_field = 1; i_field <= _e2; ++i_field) {
      { const int _e3 = n_points;
      for (ic = 1; ic <= _e3; ++ic) {
        res_source_fields(ic, i_field) = (res_source_fields(ic, i_field) - (entdet_mass_d(ic) * entdet_fields(ic, i_field)));
      } }
    } }
  } else {
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      res_source_super(ic, i_det) = (res_source_super(ic, i_det) + entdet_mass_d(ic));
    } }
    { const int _e5 = n_fields_tot;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        res_source_fields(ic, i_field) = (res_source_fields(ic, i_field) + (entdet_mass_d(ic) * entdet_fields(ic, i_field)));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
