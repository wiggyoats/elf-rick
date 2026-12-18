// scatcs_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/scatcs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// scatcs (scatcs_mod.f90 lines 48-87)
void scatcs(int jpwav, double* scs_p, double* wavenm_p) {
  V1<double> scs{scs_p, 1};
  V1<double> wavenm{wavenm_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SCATCS";
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double xlamda = uninit_value<double>();
  [[maybe_unused]] double chi = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= 45; ++_i1)
    scs(_i1) = 0.0;
  { const int _e2 = 143;
  for (jw = 46; jw <= _e2; ++jw) {
    xlamda = (wavenm(jw) * 1.0e-3);
    chi = (((0.389 * xlamda) + ((0.09426 / xlamda))) - 0.3228);
    scs(jw) = (4.02e-28 * (frpow(xlamda, (((-4.0) - chi)))));
  } }
  { const int _e3 = jpwav;
  for (jw = 144; jw <= _e3; ++jw) {
    xlamda = (wavenm(jw) * 1.0e-3);
    scs(jw) = (4.02e-28 * (frpow(xlamda, ((-4.04)))));
  } }
  return;
}

}  // namespace lfric::physics::uk
