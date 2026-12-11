// umerf_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/umerf_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// umerf (umerf_mod.f90 lines 42-52)
double umerf(double x) {
  double umerf = uninit_value<double>();
  umerf = std::erf(x);
  return umerf;
}

}  // namespace lfric::physics::uk
