// thp_det_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/thp_det_mod-6a.hpp"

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

namespace lfric::physics {

// thp_det_6a (thp_det_mod-6a.f90 lines 46-197)
void thp_det_6a(int npnts, double* exkp1_p, double* pkp1_p, double* thekp1_p, double* qekp1_p, double* watldekp1_p, double* watldpkp1_p, double* xsbmin_p, lg* bwkp1_p, lg* bgmkp1_p, double* qpkp1_p, double* thpkp1_p, int* idx_p, int ni) {
  using water_constants_mod::lc;
  using planet_constants_mod::ls;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::rv;
  V1<double> exkp1{exkp1_p, 1};
  V1<double> pkp1{pkp1_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> watldekp1{watldekp1_p, 1};
  V1<double> watldpkp1{watldpkp1_p, 1};
  V1<double> xsbmin{xsbmin_p, 1};
  V1<lg> bwkp1{bwkp1_p, 1};
  V1<lg> bgmkp1{bgmkp1_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "THP_DET_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] A1<double> tpkp1(1, npnts);
  [[maybe_unused]] A1<double> qspkp1(1, npnts);
  [[maybe_unused]] double dqsdth = uninit_value<double>();
  [[maybe_unused]] double el = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (m = 1; m <= _e1; ++m) {
    i = idx(m);
    if (bgmkp1(i)) {
      thpkp1(i) = thekp1(i);
      tpkp1(i) = (thpkp1(i) * exkp1(i));
    } else {
      thpkp1(i) = ((((thekp1(i) * (((1.0 + (c_virtual * qekp1(i))) - watldekp1(i)))) + xsbmin(i))) / (((1.0 + (c_virtual * qpkp1(i))) - watldpkp1(i))));
      tpkp1(i) = (thpkp1(i) * exkp1(i));
    }
  } }
  qsat(ptr(qspkp1), ptr(tpkp1), ptr(pkp1), npnts);
  { const int _e2 = 3;
  for (j = 1; j <= _e2; ++j) {
    { const int _e3 = ni;
    for (m = 1; m <= _e3; ++m) {
      i = idx(m);
      if (bgmkp1(i)) {
        if (bwkp1(i)) {
          el = lc;
        } else {
          el = ls;
        }
        dqsdth = ((el * qspkp1(i)) / ((((rv * exkp1(i)) * thpkp1(i)) * thpkp1(i))));
        thpkp1(i) = (((((thekp1(i) * (((1.0 + (c_virtual * qekp1(i))) - watldekp1(i)))) - ((thpkp1(i) * c_virtual) * ((qspkp1(i) - (thpkp1(i) * dqsdth))))) + xsbmin(i))) / (((1.0 + ((c_virtual * thpkp1(i)) * dqsdth)) - watldpkp1(i))));
        tpkp1(i) = (thpkp1(i) * exkp1(i));
      }
    } }
    qsat(ptr(qspkp1), ptr(tpkp1), ptr(pkp1), npnts);
  } }
  { const int _e4 = ni;
  for (m = 1; m <= _e4; ++m) {
    i = idx(m);
    if (bgmkp1(i)) {
      qpkp1(i) = qspkp1(i);
    }
  } }
  return;
}

}  // namespace lfric::physics
