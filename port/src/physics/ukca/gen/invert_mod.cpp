// invert_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/invert_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/ludcmp_mod.hpp"
#include "physics/ukca/gen/lubksb_mod.hpp"

namespace lfric::physics::uk {

// invert (invert_mod.f90 lines 47-99)
void invert(double* a_p, double* ainv_p, double* acopy_p, int* indx_p, int np) {
  V2<double> a{a_p, 1, (np), 1, (np)};
  V2<double> ainv{ainv_p, 1, (np), 1, (np)};
  V2<double> acopy{acopy_p, 1, (np), 1, (np)};
  V1<int> indx{indx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INVERT";
  [[maybe_unused]] double d = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = np;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = np;
    for (j = 1; j <= _e2; ++j) {
      ainv(i, j) = 0.0;
    } }
    ainv(i, i) = 1.0;
  } }
  { const int _e3 = np;
  for (i = 1; i <= _e3; ++i) {
    { const int _e4 = np;
    for (j = 1; j <= _e4; ++j) {
      acopy(i, j) = a(i, j);
    } }
  } }
  ludcmp(ptr(acopy), np, np, ptr(indx), d);
  { const int _e5 = np;
  for (j = 1; j <= _e5; ++j) {
    lubksb(ptr(acopy), np, np, ptr(indx), &ainv(1, j));
  } }
  return;
}

}  // namespace lfric::physics::uk
