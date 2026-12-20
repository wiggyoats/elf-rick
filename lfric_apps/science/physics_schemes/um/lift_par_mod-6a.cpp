// lift_par_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/lift_par_mod-6a.hpp"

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
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"

namespace lfric::physics {

// lift_par_6a (lift_par_mod-6a.f90 lines 46-441)
void lift_par_6a(int k, int npnts, int n_wtrac, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qclek_p, double* qcfek_p, double* qclekp1_p, double* qcfekp1_p, double* pkp1_p, double* exkp1_p, double* thpk_p, double* qpk_p, double* qclpk_p, double* qcfpk_p, double* ekp14_p, double* ekp34_p, lg l_q_interact, lg* bwkp1_p, void* wtrac_e_p, void* wtrac_p_p, lg* bgmkp1_p, double* thpkp1_p, double* qpkp1_p, double* qclpkp1_p, double* qcfpkp1_p, double* qlkp1_p, double* qfkp1_p, double* frezkp1_p, int* idx_p, int ni) {
  using water_constants_mod::lc;
  using planet_constants_mod::ls;
  using planet_constants_mod::lfrcp;
  using planet_constants_mod::cp;
  using planet_constants_mod::rv;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<double> thek{thek_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> qek{qek_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> qclek{qclek_p, 1};
  V1<double> qcfek{qcfek_p, 1};
  V1<double> qclekp1{qclekp1_p, 1};
  V1<double> qcfekp1{qcfekp1_p, 1};
  V1<double> pkp1{pkp1_p, 1};
  V1<double> exkp1{exkp1_p, 1};
  V1<double> thpk{thpk_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> ekp14{ekp14_p, 1};
  V1<double> ekp34{ekp34_p, 1};
  V1<lg> bwkp1{bwkp1_p, 1};
  V1<lg> bgmkp1{bgmkp1_p, 1};
  V1<double> thpkp1{thpkp1_p, 1};
  V1<double> qpkp1{qpkp1_p, 1};
  V1<double> qclpkp1{qclpkp1_p, 1};
  V1<double> qcfpkp1{qcfpkp1_p, 1};
  V1<double> qlkp1{qlkp1_p, 1};
  V1<double> qfkp1{qfkp1_p, 1};
  V1<double> frezkp1{frezkp1_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LIFT_PAR_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int i_wt = uninit_value<int>();
  [[maybe_unused]] A1<double> tpkp1(1, npnts);
  [[maybe_unused]] A1<double> thpkp1dry(1, npnts);
  [[maybe_unused]] A1<double> qpkp1dry(1, npnts);
  [[maybe_unused]] A1<double> qspkp1(1, npnts);
  [[maybe_unused]] double dqsdth = uninit_value<double>();
  [[maybe_unused]] double el = uninit_value<double>();
  [[maybe_unused]] A1<double> factor(1, npnts);
  [[maybe_unused]] double lbycpexner = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (m = 1; m <= _e1; ++m) {
    i = idx(m);
    factor(i) = (1.0 / ((((1.0 + ekp14(i))) * ((1.0 + ekp34(i))))));
    thpkp1(i) = ((((thpk(i) + (ekp14(i) * thek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * thekp1(i)))) * factor(i));
    qpkp1(i) = ((((qpk(i) + (ekp14(i) * qek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * qekp1(i)))) * factor(i));
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("lift_par_6a: lines 230-239 not ported (not run in the BOMEX reference)");
  }
  if (l_q_interact) {
    { const int _e2 = ni;
    for (m = 1; m <= _e2; ++m) {
      i = idx(m);
      qclpkp1(i) = ((((qclpk(i) + (ekp14(i) * qclek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * qclekp1(i)))) * factor(i));
      qcfpkp1(i) = ((((qcfpk(i) + (ekp14(i) * qcfek(i))) + ((((1.0 + ekp14(i))) * ekp34(i)) * qcfekp1(i)))) * factor(i));
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("lift_par_6a: lines 259-274 not ported (not run in the BOMEX reference)");
    }
  } else {
    { const int _enp = ni;
    for (m = 1; m <= _enp; ++m) {
      i = idx(m);
      qclpkp1(i) = (qclpk(i) * factor(i));
      qcfpkp1(i) = (qcfpk(i) * factor(i));
    } }
  }
  if (l_wtrac_conv) {
    throw std::runtime_error("lift_par_6a: lines 293-294 not ported (not run in the BOMEX reference)");
  }
  { const int _e3 = ni;
  for (m = 1; m <= _e3; ++m) {
    i = idx(m);
    if (bwkp1(i)) {
      frezkp1(i) = (-qcfpkp1(i));
      qcfpkp1(i) = 0.0;
      qclpkp1(i) = (qclpkp1(i) - frezkp1(i));
    } else {
      frezkp1(i) = qclpkp1(i);
      qclpkp1(i) = 0.0;
      qcfpkp1(i) = (qcfpkp1(i) + frezkp1(i));
    }
    thpkp1(i) = (thpkp1(i) + ((frezkp1(i) * lfrcp) / exkp1(i)));
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("lift_par_6a: lines 320-322 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = ni;
  for (m = 1; m <= _e4; ++m) {
    i = idx(m);
    tpkp1(i) = (thpkp1(i) * exkp1(i));
    thpkp1dry(i) = thpkp1(i);
    qpkp1dry(i) = qpkp1(i);
  } }
  qsat(ptr(qspkp1), ptr(tpkp1), ptr(pkp1), npnts);
  { const int _e5 = 3;
  for (j = 1; j <= _e5; ++j) {
    { const int _e6 = ni;
    for (m = 1; m <= _e6; ++m) {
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
  { const int _e7 = ni;
  for (m = 1; m <= _e7; ++m) {
    i = idx(m);
    if (bwkp1(i)) {
      qlkp1(i) = (qpkp1dry(i) - qspkp1(i));
      qfkp1(i) = 0.0;
    } else {
      qfkp1(i) = (qpkp1dry(i) - qspkp1(i));
      qlkp1(i) = 0.0;
    }
    qlkp1(i) = fmax2(qlkp1(i), (-qclpkp1(i)));
    qfkp1(i) = fmax2(qfkp1(i), (-qcfpkp1(i)));
    thpkp1(i) = (thpkp1dry(i) + ((((lc * qlkp1(i)) + (ls * qfkp1(i)))) / ((cp * exkp1(i)))));
    tpkp1(i) = (thpkp1(i) * exkp1(i));
    qclpkp1(i) = (qclpkp1(i) + qlkp1(i));
    qcfpkp1(i) = (qcfpkp1(i) + qfkp1(i));
    qpkp1(i) = ((qpkp1dry(i) - qlkp1(i)) - qfkp1(i));
  } }
  if (l_wtrac_conv) {
    throw std::runtime_error("lift_par_6a: lines 415-425 not ported (not run in the BOMEX reference)");
  }
  qsat(ptr(qspkp1), ptr(tpkp1), ptr(pkp1), npnts);
  { const int _e8 = ni;
  for (m = 1; m <= _e8; ++m) {
    i = idx(m);
    bgmkp1(i) = ((qpkp1(i) > (0.9999 * qspkp1(i))));
  } }
  return;
}

}  // namespace lfric::physics
