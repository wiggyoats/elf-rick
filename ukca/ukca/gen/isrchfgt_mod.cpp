// isrchfgt_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/isrchfgt_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// isrchfgt (isrchfgt_mod.f90 lines 53-91)
int isrchfgt(int n, double* xx_p, double x) {
  V1<double> xx{xx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ISRCHFGT";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int ju = uninit_value<int>();
  [[maybe_unused]] int jm = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int isrchfgt = uninit_value<int>();
  jl = 0;
  ju = (n + 1);
  { while (((ju - jl) > 1)) {
    jm = (((ju + jl)) / 2);
    if ((bool(((xx(n) > xx(1)))) == bool(((x > xx(jm)))))) {
      jl = jm;
    } else {
      ju = jm;
    }
  } }
  isrchfgt = (jl + 1);
  return isrchfgt;
  return isrchfgt;
}

}  // namespace lfric::physics::uk
