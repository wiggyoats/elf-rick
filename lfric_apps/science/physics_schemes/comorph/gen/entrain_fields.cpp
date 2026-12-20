// entrain_fields (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/entrain_fields.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// entrain_fields (entrain_fields.f90 lines 29-92)
void entrain_fields(int n_points, int n_points_par_super, int n_points_ent_super, int n_fields_tot, float* ent_mass_d_p, float* massflux_d_p, float* ent_fields_p, float* par_fields_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::min_float;
  V1<float> ent_mass_d{ent_mass_d_p, 1};
  V1<float> massflux_d{massflux_d_p, 1};
  V2<float> ent_fields{ent_fields_p, 1, (n_points_ent_super), 1, (n_fields_tot)};
  V2<float> par_fields{par_fields_p, 1, (n_points_par_super), 1, (n_fields_tot)};
  [[maybe_unused]] A1<float> weight(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    weight(ic) = (ent_mass_d(ic) / fmax2(massflux_d(ic), min_float));
  } }
  { const int _e2 = n_fields_tot;
  for (i_field = 1; i_field <= _e2; ++i_field) {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      par_fields(ic, i_field) = ((((one - weight(ic))) * par_fields(ic, i_field)) + (weight(ic) * ent_fields(ic, i_field)));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
