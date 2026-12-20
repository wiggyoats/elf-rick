// vectlib_mod (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/vectlib_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::hoc {

// powr_v (vectlib_mod.f90 lines 108-121)
void powr_v(int& n, double* x_p, double& power, double* z_p) {
  V1<double> x{x_p, 1};
  V1<double> z{z_p, 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<double> y(1, n);
  [[maybe_unused]] int l_n = uninit_value<int>();
  throw std::runtime_error("powr_v: lines 117-120 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::hoc
