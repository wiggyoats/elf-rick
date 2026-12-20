// linear_qs_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/linear_qs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"
#include "science/physics_schemes/comorph/gen/set_dqsatdt.hpp"

namespace lfric::physics::cm {

// linear_qs_set_ref (linear_qs_mod.f90 lines 47-141)
void linear_qs_set_ref(int n_points, float* pressure_p, float* linear_qs_super_p) {
  using comorph_constants_mod::melt_temp;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using linear_qs_mod::i_qsat_liq_ref;
  using linear_qs_mod::i_qsat_ice_ref;
  using linear_qs_mod::i_dqsatdt_liq;
  using linear_qs_mod::i_dqsatdt_ice;
  V1<float> pressure{pressure_p, 1};
  V2<float> linear_qs_super{linear_qs_super_p, 1, (n_points), 1, (n_linear_qs_fields)};
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, n_points);
  [[maybe_unused]] A1<float> temperature(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  set_qsat_liq(n_points, &linear_qs_super(1, i_ref_temp), ptr(pressure), &linear_qs_super(1, i_qsat_liq_ref));
  set_dqsatdt_liq(n_points, &linear_qs_super(1, i_ref_temp), &linear_qs_super(1, i_qsat_liq_ref), &linear_qs_super(1, i_dqsatdt_liq));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    temperature(ic) = fmin2(linear_qs_super(ic, i_ref_temp), melt_temp);
  } }
  set_qsat_ice(n_points, ptr(temperature), ptr(pressure), &linear_qs_super(1, i_qsat_ice_ref));
  set_dqsatdt_ice(n_points, ptr(temperature), &linear_qs_super(1, i_qsat_ice_ref), &linear_qs_super(1, i_dqsatdt_ice));
  nc = 0;
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    if ((linear_qs_super(ic, i_ref_temp) > melt_temp)) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    { const int _e3 = nc;
    for (ic2 = 1; ic2 <= _e3; ++ic2) {
      ic = index_ic(ic2);
      linear_qs_super(ic, i_qsat_ice_ref) = (linear_qs_super(ic, i_qsat_ice_ref) + (linear_qs_super(ic, i_dqsatdt_ice) * ((linear_qs_super(ic, i_ref_temp) - melt_temp))));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
