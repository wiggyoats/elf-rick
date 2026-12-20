// calc_qvl_supersat (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_qvl_supersat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/linear_qs_mod.hpp"
#include "science/physics_schemes/comorph/modules/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_cp_tot.hpp"
#include "science/physics_schemes/comorph/gen/lat_heat_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp_dry.hpp"
#include "science/physics_schemes/comorph/gen/calc_q_tot.hpp"

namespace lfric::physics::cm {

// calc_qvl_supersat (calc_qvl_supersat.f90 lines 29-130)
void calc_qvl_supersat(int n_points, int n_points_super, float* pressure_p, float* temperature_p, float* q_vap_p, float* q_cond_p, float* qvl_supersat_p, float* virt_temp_noliq_p, float* linear_qs_p) {
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::i_cond_cl;
  using linear_qs_mod::n_linear_qs_fields;
  using linear_qs_mod::i_ref_temp;
  using linear_qs_mod::i_qsat_liq_ref;
  using linear_qs_mod::i_dqsatdt_liq;
  using lat_heat_mod::i_phase_change_evp;
  V1<float> pressure{pressure_p, 1};
  V1<float> temperature{temperature_p, 1};
  V1<float> q_vap{q_vap_p, 1};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V1<float> qvl_supersat{qvl_supersat_p, 1};
  V1<float> virt_temp_noliq{virt_temp_noliq_p, 1};
  V2<float> linear_qs{linear_qs_p, 1, (n_points), 1, (n_linear_qs_fields)};
  [[maybe_unused]] A1<float> temperature_l(1, n_points);
  [[maybe_unused]] A1<float> q_vap_l(1, n_points);
  [[maybe_unused]] A1<float> cp_tot(1, n_points);
  [[maybe_unused]] A1<float> q_tot(1, n_points);
  [[maybe_unused]] A1<float> qsat(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  set_cp_tot(n_points, n_points_super, ptr(q_vap), ptr(q_cond), ptr(cp_tot));
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    temperature_l(ic) = temperature(ic);
  } }
  lat_heat_incr(n_points, n_points, i_phase_change_evp, ptr(cp_tot), ptr(temperature_l), nullptr, nullptr, &q_cond(1, i_cond_cl));
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    q_vap_l(ic) = (q_vap(ic) + q_cond(ic, i_cond_cl));
  } }
  if ((linear_qs_p != nullptr)) {
    { const int _e3 = n_points;
    for (ic = 1; ic <= _e3; ++ic) {
      qsat(ic) = (linear_qs(ic, i_qsat_liq_ref) + (((temperature_l(ic) - linear_qs(ic, i_ref_temp))) * linear_qs(ic, i_dqsatdt_liq)));
    } }
  } else {
    set_qsat_liq(n_points, ptr(temperature_l), ptr(pressure), ptr(qsat));
  }
  { const int _e4 = n_points;
  for (ic = 1; ic <= _e4; ++ic) {
    qvl_supersat(ic) = (q_vap_l(ic) - qsat(ic));
  } }
  calc_virt_temp_dry(n_points, ptr(temperature_l), ptr(q_vap_l), ptr(virt_temp_noliq));
  calc_q_tot(n_points, n_points_super, ptr(q_vap), ptr(q_cond), ptr(q_tot));
  { const int _e5 = n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    virt_temp_noliq(ic) = (virt_temp_noliq(ic) / ((one + q_tot(ic))));
  } }
  return;
}

}  // namespace lfric::physics::cm
