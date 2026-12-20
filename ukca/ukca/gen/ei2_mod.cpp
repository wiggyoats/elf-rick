// ei2_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ei2_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/ei1_mod.hpp"

namespace lfric::physics::uk {

// ei2 (ei2_mod.f90 lines 48-80)
double ei2(double x) {
  const double thresh = 0.10e-15;
  const double xmax = 50.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "EI2";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  double ei2 = uninit_value<double>();
  if ((x <= thresh)) {
    ei2 = 1.00;
  } else if ((x >= xmax)) {
    ei2 = 0.0;
  } else {
    ei2 = (std::exp((-x)) - (x * ei1(x)));
  }
  return ei2;
  return ei2;
}

}  // namespace lfric::physics::uk
