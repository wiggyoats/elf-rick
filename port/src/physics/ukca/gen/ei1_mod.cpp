// ei1_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ei1_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ei1 (ei1_mod.f90 lines 49-133)
double ei1(double x) {
  const double thresh = 1.0e-35;
  const double xmax = 50.0;
  const double a011 = (-0.57721566);
  const double a012 = 0.99999193;
  const double a013 = (-0.24991055);
  const double a014 = 0.05519968;
  const double a015 = (-0.00976004);
  const double a016 = 0.00107857;
  const double a1101 = 8.5733285301;
  const double a1102 = 18.0590169520;
  const double a1103 = 8.6347608925;
  const double a1104 = 0.2677737343;
  const double b1101 = 9.5733223454;
  const double b1102 = 25.6329561486;
  const double b1103 = 21.0996530827;
  const double b1104 = 3.9584969228;
  const double a10inf1 = 4.03640;
  const double a10inf2 = 1.15198;
  const double b10inf1 = 5.03637;
  const double b10inf2 = 4.19160;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "EI1";
  [[maybe_unused]] double top = uninit_value<double>();
  [[maybe_unused]] double bot = uninit_value<double>();
  [[maybe_unused]] double x2 = uninit_value<double>();
  [[maybe_unused]] double x3 = uninit_value<double>();
  [[maybe_unused]] double x4 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  double ei1 = uninit_value<double>();
  if ((x < 0.0)) {
    throw std::runtime_error("ei1: lines 99-101 not ported (not run in the BOMEX reference)");
  }
  if ((x <= thresh)) {
    ei1 = 86.9210129;
  } else if ((((x > thresh)) && ((x <= 1.0)))) {
    ei1 = ((((((a011 + (a012 * x)) + (a013 * (fipow(x, (2))))) + (a014 * (fipow(x, (3))))) + (a015 * (fipow(x, (4))))) + (a016 * (fipow(x, (5))))) - std::log(x));
  } else if ((((x > 1.0)) && ((x <= 10.0)))) {
    x2 = (x * x);
    x3 = (x2 * x);
    x4 = (x3 * x);
    top = ((((x4 + (a1101 * x3)) + (a1102 * x2)) + (a1103 * x)) + a1104);
    bot = ((((x4 + (b1101 * x3)) + (b1102 * x2)) + (b1103 * x)) + b1104);
    ei1 = (top / (((bot * x) * std::exp(x))));
  } else if ((((x > 10.0)) && ((x < xmax)))) {
    x2 = (x * x);
    top = ((x2 + (a10inf1 * x)) + a10inf2);
    bot = ((x2 + (b10inf1 * x)) + b10inf2);
    ei1 = (top / (((bot * x) * std::exp(x))));
  } else if ((x >= xmax)) {
    ei1 = 0.0;
  }
  return ei1;
  return ei1;
}

}  // namespace lfric::physics::uk
