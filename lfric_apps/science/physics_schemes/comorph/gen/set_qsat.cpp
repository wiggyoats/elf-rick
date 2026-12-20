// set_qsat (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_qsat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// set_qsat_liq (set_qsat.f90 lines 38-62)
void set_qsat_liq(int n_points, float* temperature_p, float* pressure_p, float* qsat_p) {
  V1<float> temperature{temperature_p, 1};
  V1<float> pressure{pressure_p, 1};
  V1<float> qsat{qsat_p, 1};
  qsat_wat_mix(ptr(qsat), ptr(temperature), ptr(pressure), n_points);
  return;
}

// set_qsat_ice (set_qsat.f90 lines 69-93)
void set_qsat_ice(int n_points, float* temperature_p, float* pressure_p, float* qsat_p) {
  V1<float> temperature{temperature_p, 1};
  V1<float> pressure{pressure_p, 1};
  V1<float> qsat{qsat_p, 1};
  qsat_mix(ptr(qsat), ptr(temperature), ptr(pressure), n_points);
  return;
}

}  // namespace lfric::physics::cm
