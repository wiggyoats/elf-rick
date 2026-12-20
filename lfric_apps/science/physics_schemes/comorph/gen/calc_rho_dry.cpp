// calc_rho_dry (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_rho_dry.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"

namespace lfric::physics::cm {

// calc_rho_dry (calc_rho_dry.f90 lines 29-69)
void calc_rho_dry(int n_points, float* temperature_p, float* q_vap_p, float* pressure_p, float* rho_dry_p) {
  using comorph_constants_mod::r_dry;
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> pressure{pressure_p, 1};
  V1<float> rho_dry{rho_dry_p, 1};
  [[maybe_unused]] A1<float> virt_temp_dry(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  calc_virt_temp_dry(n_points, ptr(temperature), ptr(q_vap), ptr(virt_temp_dry));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    rho_dry(ic) = (pressure(ic) / ((r_dry * virt_temp_dry(ic))));
  } }
  return;
}

}  // namespace lfric::physics::cm
