// activate_cond (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/activate_cond.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// activate_cond (activate_cond.f90 lines 29-126)
void activate_cond(int n_points, int& nc, int* index_ic_p, float* qsat_liq_ref_p, float* dqsatdt_liq_p, float* ref_temp_p, float* temperature_p, float* q_vap_p, float* q_cond_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::q_activate;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> qsat_liq_ref{qsat_liq_ref_p, 1};
  V1<float> dqsatdt_liq{dqsatdt_liq_p, 1};
  V1<float> ref_temp{ref_temp_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> q_cond{q_cond_p, 1};
  [[maybe_unused]] lg l_any_activate = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int ic = uninit_value<int>();
  l_any_activate = false;
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    if ((!(q_cond(ic) > zero))) {
      if ((q_vap(ic) >= (qsat_liq_ref(ic) + (dqsatdt_liq(ic) * ((temperature(ic) - ref_temp(ic))))))) {
        q_cond(ic) = q_activate;
        l_any_activate = true;
      }
    }
  } }
  if (l_any_activate) {
    nc = 0;
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      if ((q_cond(ic) > zero)) {
        nc = (nc + 1);
        index_ic(nc) = ic;
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
