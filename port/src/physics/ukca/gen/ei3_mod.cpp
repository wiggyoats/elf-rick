// ei3_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ei3_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/ei2_mod.hpp"

namespace lfric::physics::uk {

// ei3 (ei3_mod.f90 lines 48-80)
double ei3(double x) {
  const double thresh = 0.10e-7;
  const double xmax = 50.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "EI3";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  double ei3 = uninit_value<double>();
  if ((x <= thresh)) {
    ei3 = 0.50;
  } else if ((x >= xmax)) {
    ei3 = 0.0;
  } else {
    ei3 = (((std::exp((-x)) - (x * ei2(x)))) * 0.5);
  }
  return ei3;
  return ei3;
}

}  // namespace lfric::physics::uk
