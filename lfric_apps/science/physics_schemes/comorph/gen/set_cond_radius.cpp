// set_cond_radius (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_cond_radius.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// set_cond_radius (set_cond_radius.f90 lines 31-89)
void set_cond_radius(int n_points, float r_min_cond, float rho_cond, float* q_cond_p, float* n_cond_p, float* r_cond_p) {
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::pi;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::third;
  using comorph_constants_mod::four_thirds;
  V1<float> q_cond{q_cond_p, 1};
  V1<float> n_cond{n_cond_p, 1};
  V1<float> r_cond{r_cond_p, 1};
  const float sqrt_min_float_recip = (one / sqrt_min_float);
  const float sqrt_min_float_p1o3 = frpow(sqrt_min_float, third);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    r_cond(ic) = (sqrt_min_float_p1o3 * frpow(((((sqrt_min_float_recip * q_cond(ic))) / ((((four_thirds * pi) * rho_cond) * n_cond(ic))))), third));
  } }
  if ((r_min_cond > zero)) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      r_cond(ic) = fmax2(r_cond(ic), r_min_cond);
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
