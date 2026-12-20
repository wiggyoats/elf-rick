// acsh2so4_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/acsh2so4_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_parpho_mod.hpp"

namespace lfric::physics::uk {

// acsh2so4 (acsh2so4_mod.f90 lines 47-83)
void acsh2so4(double* ah2so4_p) {
  using ukca_parpho_mod::jpwav;
  V1<double> ah2so4{ah2so4_p, 1};
  A1<double> ah2so4d = mk1<double>(1, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 211.00, 281.00, 281.00, 345.00, 345.00, 382.00, 382.00, 332.00, 332.00, 248.00, 248.00, 163.00, 163.00, 109.00, 109.00, 58.80, 58.80, 58.80, 31.30, 31.30, 31.30, 14.50, 14.50, 14.50, 6.18, 6.18, 2.56, 2.46, 2.56, 0.98, 0.98, 0.98, 0.39, 0.39, 0.14, 0.14, 0.05, 0.05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ACSH2SO4";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= jpwav; ++_i1)
    ah2so4(_i1) = ((1.0e-20 * ah2so4d(_i1)) * 0.016);
}

}  // namespace lfric::physics::uk
