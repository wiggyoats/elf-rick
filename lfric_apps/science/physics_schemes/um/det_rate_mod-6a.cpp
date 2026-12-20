// det_rate_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/det_rate_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"

namespace lfric::physics {

// det_rate_6a (det_rate_mod-6a.f90 lines 45-270)
void det_rate_6a(int npnts, double* exkp1_p, double* thek_p, double* thekp1_p, double* thpk_p, double* thpkp1_p, double* thrk_p, double* qek_p, double* qekp1_p, double* qpk_p, double* qpkp1_p, double* qrk_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, double* ekp14_p, double* ekp34_p, double* deltak_p, int* idx_p, int ni) {
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  using planet_constants_mod::cp;
  using planet_constants_mod::ls;
  using cv_run_mod::fdet_opt;
  V1<double> exkp1{exkp1_p, 1};
  V1<double> thek{thek_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<double> thrk{thrk_p, 1};
  V1<double> qek{qek_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<double> qrk{qrk_p, 1};
  V1<double> qlkp1{qlkp1_p, 1};
  V1<double> qfkp1{qfkp1_p, 1};
  V1<double> frezkp1{frezkp1_p, 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> ekp34{ekp34_p, 1};
  V1<double> deltak{deltak_p, 1};
  V1<int> idx{idx_p, 1};
  const double eps = std::numeric_limits<double>::epsilon();
  const std::string routinename = "DET_RATE_6A";
  const int zhook_in = 0;
  const int zhook_out = 1;
  [[maybe_unused]] A1<double> deltaqk(1, npnts);
  [[maybe_unused]] A1<double> deltathk(1, npnts);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int errorstatus = uninit_value<int>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double denom = uninit_value<double>();
  [[maybe_unused]] double numer = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (m = 1; m <= _e1; ++m) {
    i = idx(m);
    factor = (((ekp14(i) * qek(i)) + ((((1.0 + ekp14(i))) * ekp34(i)) * qekp1(i))) - ((((1.0 + ekp14(i))) * ((1.0 + ekp34(i)))) * (((qpkp1(i) + qlkp1(i)) + qfkp1(i)))));
    numer = (qpk(i) + factor);
    denom = (qrk(i) + factor);
    if ((std::abs(denom) <= (eps * std::abs(numer)))) {
      deltaqk(i) = 1.1;
    } else {
      deltaqk(i) = (numer / denom);
    }
  } }
  { const int _e2 = ni;
  for (m = 1; m <= _e2; ++m) {
    i = idx(m);
    factor = (((ekp14(i) * thek(i)) + ((((1.0 + ekp14(i))) * ekp34(i)) * thekp1(i))) - ((((1.0 + ekp14(i))) * ((1.0 + ekp34(i)))) * ((thpkp1(i) - (((((lc * qlkp1(i)) + (ls * qfkp1(i))) + (lf * frezkp1(i)))) / ((cp * exkp1(i))))))));
    numer = (thpk(i) + factor);
    denom = (thrk(i) + factor);
    if ((std::abs(denom) <= (eps * std::abs(numer)))) {
      deltathk(i) = 1.1;
    } else {
      deltathk(i) = (numer / denom);
    }
  } }
  if ((fdet_opt == 0)) {
    throw std::runtime_error("det_rate_6a: lines 221-224 not ported (not run in the BOMEX reference)");
  } else if ((((fdet_opt == 1) || (fdet_opt == 2)) || (fdet_opt == 3))) {
    { const int _e3 = ni;
    for (m = 1; m <= _e3; ++m) {
      i = idx(m);
      deltak(i) = deltathk(i);
    } }
  } else {
    throw std::runtime_error("det_rate_6a: lines 232-234 not ported (not run in the BOMEX reference)");
  }
  if (((fdet_opt == 0) || (fdet_opt == 1))) {
    throw std::runtime_error("det_rate_6a: lines 243-250 not ported (not run in the BOMEX reference)");
  } else if (((fdet_opt == 2) || (fdet_opt == 3))) {
    { const int _e4 = ni;
    for (m = 1; m <= _e4; ++m) {
      i = idx(m);
      if ((deltathk(i) <= 0.0)) {
        deltak(i) = 0.0;
      } else if ((deltaqk(i) >= 1.0)) {
        deltak(i) = 1.0;
      }
    } }
  }
  return;
}

}  // namespace lfric::physics
