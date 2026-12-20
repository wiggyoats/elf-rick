// sat_adjust (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/sat_adjust.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"
#include "science/physics_schemes/comorph/gen/set_dqsatdt.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"

namespace lfric::physics::cm {

// sat_adjust (sat_adjust.f90 lines 30-126)
void sat_adjust(int n_points, lg l_update_q, float* pressure_p, float* temperature_p, float* q_vap_p, float* q_cl_p, float* cp_tot_p) {
  using comorph_constants_mod::one;
  using lat_heat_mod::i_phase_change_con;
  V1<float> pressure{pressure_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V1<float> q_cl{q_cl_p, 1};
  V1<float> cp_tot{cp_tot_p, 1};
  [[maybe_unused]] A1<float> qsat(1, n_points);
  [[maybe_unused]] A1<float> dqsatdt(1, n_points);
  [[maybe_unused]] A1<float> dq(1, n_points);
  [[maybe_unused]] A1<float> l_con(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  set_qsat_liq(n_points, ptr(temperature), ptr(pressure), ptr(qsat));
  set_dqsatdt_liq(n_points, ptr(temperature), ptr(qsat), ptr(dqsatdt));
  set_l_con(n_points, ptr(temperature), ptr(l_con));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    dq(ic) = (((q_vap(ic) - qsat(ic))) / ((one + (dqsatdt(ic) * ((l_con(ic) / cp_tot(ic)))))));
  } }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    dq(ic) = fmax2(dq(ic), (-q_cl(ic)));
  } }
  lat_heat_incr(n_points, n_points, i_phase_change_con, ptr(cp_tot), ptr(temperature), nullptr, nullptr, ptr(dq));
  if (l_update_q) {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      q_vap(ic) = (q_vap(ic) - dq(ic));
      q_cl(ic) = (q_cl(ic) + dq(ic));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
