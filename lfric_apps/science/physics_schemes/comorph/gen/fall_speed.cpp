// fall_speed (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/fall_speed.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// fall_speed (fall_speed.f90 lines 30-142)
void fall_speed(int n_points, float area_coef, float rho_cond, float* rho_air_p, float* r_cond_p, float* wf_cond_p) {
  using comorph_constants_mod::sqrt_min_delta;
  using comorph_constants_mod::gravity;
  using comorph_constants_mod::kin_visc;
  using comorph_constants_mod::drag_coef_cond;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::two;
  using comorph_constants_mod::six;
  using comorph_constants_mod::half;
  using comorph_constants_mod::four_thirds;
  V1<float> rho_air{rho_air_p, 1};
  V1<float> r_cond{r_cond_p, 1};
  V1<float> wf_cond{wf_cond_p, 1};
  const float six_kin_visc = (six * kin_visc);
  const float six_kin_visc_sq = (six_kin_visc * six_kin_visc);
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    wf_cond(ic) = ((((((((two * drag_coef_cond) * gravity) * (((rho_cond / rho_air(ic)) - one))) * ((one / ((six_kin_visc_sq * area_coef))))) * four_thirds) * r_cond(ic)) * r_cond(ic)) * r_cond(ic));
  } }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    if ((wf_cond(ic) > sqrt_min_delta)) {
      wf_cond(ic) = (std::sqrt((one + wf_cond(ic))) - one);
    } else {
      wf_cond(ic) = (half * wf_cond(ic));
    }
  } }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    if ((r_cond(ic) > zero)) wf_cond(ic) = (wf_cond(ic) / r_cond(ic));
  } }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    wf_cond(ic) = (((six_kin_visc / drag_coef_cond)) * wf_cond(ic));
  } }
  return;
}

}  // namespace lfric::physics::cm
