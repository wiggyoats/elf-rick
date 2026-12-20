// update_par_radius (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/update_par_radius.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_rho_dry.hpp"

namespace lfric::physics::cm {

// update_par_radius (update_par_radius.f90 lines 30-149)
void update_par_radius(int n_points, float* det_mass_d_p, float* prev_temperature_p, float* next_temperature_p, float* prev_q_vap_p, float* next_q_vap_p, float* prev_pressure_p, float* next_pressure_p, float* prev_massflux_d_p, float* next_massflux_d_p, float* prev_radius_p, float* next_radius_p) {
  using comorph_constants_mod::third;
  using comorph_constants_mod::min_float;
  using comorph_constants_mod::min_radius;
  using comorph_constants_mod::par_radius_evol_method;
  using comorph_constants_mod::par_radius_evol_const;
  using comorph_constants_mod::par_radius_evol_volume;
  using comorph_constants_mod::par_radius_evol_no_decrease;
  using comorph_constants_mod::par_radius_evol_no_detrain;
  V1<float> det_mass_d{det_mass_d_p, 1};
  V1<float> prev_temperature{prev_temperature_p, 1};
  V1<float> next_temperature{next_temperature_p, 1};
  V1<float> prev_q_vap{prev_q_vap_p, 1};
  V1<float> next_q_vap{next_q_vap_p, 1};
  V1<float> prev_pressure{prev_pressure_p, 1};
  V1<float> next_pressure{next_pressure_p, 1};
  V1<float> prev_massflux_d{prev_massflux_d_p, 1};
  V1<float> next_massflux_d{next_massflux_d_p, 1};
  V1<float> prev_radius{prev_radius_p, 1};
  V1<float> next_radius{next_radius_p, 1};
  [[maybe_unused]] A1<float> prev_rho_dry(1, n_points);
  [[maybe_unused]] A1<float> next_rho_dry(1, n_points);
  [[maybe_unused]] int ic = uninit_value<int>();
  if ((par_radius_evol_method == par_radius_evol_const)) {
    throw std::runtime_error("update_par_radius: lines 82-84 not ported (not run in the BOMEX reference)");
  } else {
    calc_rho_dry(n_points, ptr(prev_temperature), ptr(prev_q_vap), ptr(prev_pressure), ptr(prev_rho_dry));
    calc_rho_dry(n_points, ptr(next_temperature), ptr(next_q_vap), ptr(next_pressure), ptr(next_rho_dry));
    { const auto _c1 = par_radius_evol_method;
    if (_c1 == par_radius_evol_volume) {
      throw std::runtime_error("update_par_radius: lines 99-105 not ported (not run in the BOMEX reference)");
    }
    else if (_c1 == par_radius_evol_no_decrease) {
      throw std::runtime_error("update_par_radius: lines 113-117 not ported (not run in the BOMEX reference)");
    }
    else if (_c1 == par_radius_evol_no_detrain) {
      { const int _e2 = n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        next_radius(ic) = (prev_radius(ic) * frpow(((((((next_massflux_d(ic) + det_mass_d(ic))) / fmax2(prev_massflux_d(ic), min_float))) * ((prev_rho_dry(ic) / next_rho_dry(ic))))), third));
      } }
    }
    }
  }
  { const int _e3 = n_points;
  for (ic = 1; ic <= _e3; ++ic) {
    next_radius(ic) = fmax2(next_radius(ic), min_radius);
  } }
  return;
}

}  // namespace lfric::physics::cm
