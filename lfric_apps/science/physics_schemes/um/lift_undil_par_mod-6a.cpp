// lift_undil_par_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/lift_undil_par_mod-6a.hpp"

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

// lift_undil_par_6a (lift_undil_par_mod-6a.f90 lines 46-232)
void lift_undil_par_6a(int npnts, double* pkp1_p, double* exkp1_p, double* thpk_p, double* qpk_p, double* frezkp1_p, lg* bwkp1_p, double* thpkp1_p, double* qpkp1_p, int* idx_p, int ni) {
  using water_constants_mod::lc;
  using planet_constants_mod::ls;
  using planet_constants_mod::lfrcp;
  using planet_constants_mod::cp;
  using planet_constants_mod::rv;
  V1<double> pkp1{pkp1_p, 1};
  V1<double> exkp1{exkp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> frezkp1{frezkp1_p, 1};
  V1<lg> bwkp1{bwkp1_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LIFT_UNDIL_PAR_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] A1<double> tpkp1(1, npnts);
  [[maybe_unused]] A1<double> thpkp1dry(1, npnts);
  [[maybe_unused]] A1<double> qpkp1dry(1, npnts);
  [[maybe_unused]] A1<double> qspkp1(1, npnts);
  [[maybe_unused]] double dqsdth = uninit_value<double>();
  [[maybe_unused]] double el = uninit_value<double>();
  [[maybe_unused]] A1<double> qlkp1(1, npnts);
  [[maybe_unused]] A1<double> qfkp1(1, npnts);
  [[maybe_unused]] double lbycpexner = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (m = 1; m <= _e1; ++m) {
    i = idx(m);
    thpkp1(i) = thpk(i);
    qpkp1(i) = qpk(i);
  } }
  { const int _e2 = ni;
  for (m = 1; m <= _e2; ++m) {
    i = idx(m);
    tpkp1(i) = (thpkp1(i) * exkp1(i));
    thpkp1dry(i) = thpkp1(i);
    qpkp1dry(i) = qpkp1(i);
  } }
  { const int _e3 = ni;
  for (m = 1; m <= _e3; ++m) {
    i = idx(m);
    thpkp1(i) = (thpkp1(i) + ((frezkp1(i) * lfrcp) / exkp1(i)));
  } }
  qsat(ptr(qspkp1), ptr(tpkp1), ptr(pkp1), npnts);
  { const int _e4 = 3;
  for (j = 1; j <= _e4; ++j) {
    { const int _e5 = ni;
    for (m = 1; m <= _e5; ++m) {
      i = idx(m);
      if (bwkp1(i)) {
        el = lc;
      } else {
        el = ls;
      }
      dqsdth = ((el * qspkp1(i)) / ((((rv * exkp1(i)) * thpkp1(i)) * thpkp1(i))));
      lbycpexner = (el / ((cp * exkp1(i))));
      thpkp1(i) = (((thpkp1dry(i) + (lbycpexner * (((qpkp1dry(i) - qspkp1(i)) + (thpkp1(i) * dqsdth)))))) / ((1.0 + (lbycpexner * dqsdth))));
      tpkp1(i) = (thpkp1(i) * exkp1(i));
    } }
    qsat(ptr(qspkp1), ptr(tpkp1), ptr(pkp1), npnts);
  } }
  { const int _e6 = ni;
  for (m = 1; m <= _e6; ++m) {
    i = idx(m);
    if (bwkp1(i)) {
      qlkp1(i) = (qpkp1dry(i) - qspkp1(i));
      qfkp1(i) = 0.0;
    } else {
      qfkp1(i) = (qpkp1dry(i) - qspkp1(i));
      qlkp1(i) = 0.0;
    }
    qlkp1(i) = fmax2(qlkp1(i), 0.0);
    qfkp1(i) = fmax2(qfkp1(i), 0.0);
    thpkp1(i) = (thpkp1dry(i) + ((((lc * qlkp1(i)) + (ls * qfkp1(i)))) / ((cp * exkp1(i)))));
    qpkp1(i) = ((qpkp1dry(i) - qlkp1(i)) - qfkp1(i));
  } }
  return;
}

}  // namespace lfric::physics
