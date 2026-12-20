// set_dqsatdt (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_dqsatdt.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"

namespace lfric::physics::cm {

// set_dqsatdt_liq (set_dqsatdt.f90 lines 56-94)
void set_dqsatdt_liq(int n_points, float* temperature_p, float* qsat_p, float* dqsatdt_p) {
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_float;
  V1<float> temperature{temperature_p, 1};
  V1<float> qsat{qsat_p, 1};
  V1<float> dqsatdt{dqsatdt_p, 1};
  [[maybe_unused]] A1<float> l_con(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  set_l_con(n_points, ptr(temperature), ptr(l_con));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    dqsatdt(ic) = (((qsat(ic) * ((one + (((r_vap / r_dry)) * qsat(ic))))) * l_con(ic)) / fmax2(((r_vap * temperature(ic)) * temperature(ic)), sqrt_min_float));
  } }
  return;
}

// set_dqsatdt_ice (set_dqsatdt.f90 lines 100-138)
void set_dqsatdt_ice(int n_points, float* temperature_p, float* qsat_p, float* dqsatdt_p) {
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  using comorph_constants_mod::one;
  using comorph_constants_mod::sqrt_min_float;
  V1<float> temperature{temperature_p, 1};
  V1<float> qsat{qsat_p, 1};
  V1<float> dqsatdt{dqsatdt_p, 1};
  [[maybe_unused]] A1<float> l_sub(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  set_l_sub(n_points, ptr(temperature), ptr(l_sub));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    dqsatdt(ic) = (((qsat(ic) * ((one + (((r_vap / r_dry)) * qsat(ic))))) * l_sub(ic)) / fmax2(((r_vap * temperature(ic)) * temperature(ic)), sqrt_min_float));
  } }
  return;
}

}  // namespace lfric::physics::cm
