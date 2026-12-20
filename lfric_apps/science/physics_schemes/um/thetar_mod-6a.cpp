// thetar_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/thetar_mod-6a.hpp"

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

// thetar_6a (thetar_mod-6a.f90 lines 46-285)
void thetar_6a(int npnts, double* exk_p, double* exkp1_p, double* pk_p, double* thek_p, double* thekp1_p, double* qek_p, double* qekp1_p, double* qpk_p, double* watldek_p, double* watldekp1_p, double* watldpk_p, double* watldpkp1_p, lg* bwk_p, lg* bgmk_p, double* thrk_p, double* qrk_p, int* idx_p, int ni) {
  using water_constants_mod::lc;
  using planet_constants_mod::ls;
  using planet_constants_mod::c_virtual;
  using planet_constants_mod::rv;
  using cv_run_mod::fdet_opt;
  V1<double> exk{exk_p, 1};
  V1<double> exkp1{exkp1_p, 1};
  V1<double> pk{pk_p, 1};
  V1<double> thek{thek_p, 1};
  V1<double> thekp1{thekp1_p, 1};
  V1<double> qek{qek_p, 1};
  V1<double> qekp1{qekp1_p, 1};
  V1<double> qpk{qpk_p, 1};
  V1<double> watldek{watldek_p, 1};
  V1<double> watldekp1{watldekp1_p, 1};
  V1<double> watldpk{watldpk_p, 1};
  V1<double> watldpkp1{watldpkp1_p, 1};
  V1<lg> bwk{bwk_p, 1};
  V1<lg> bgmk{bgmk_p, 1};
  V1<double> thrk{thrk_p, 1};
  V1<double> qrk{qrk_p, 1};
  V1<int> idx{idx_p, 1};
  const double a_smth = 0.5;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "THETAR_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] A1<double> trk(1, npnts);
  [[maybe_unused]] A1<double> thve(1, npnts);
  [[maybe_unused]] A1<double> qsrk(1, npnts);
  [[maybe_unused]] A1<double> watldr(1, npnts);
  [[maybe_unused]] A1<double> exr(1, npnts);
  [[maybe_unused]] A1<double> pr(1, npnts);
  [[maybe_unused]] double dqsdth = uninit_value<double>();
  [[maybe_unused]] double el = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((fdet_opt == 3)) {
    throw std::runtime_error("thetar_6a: lines 154-215 not ported (not run in the BOMEX reference)");
  } else {
    { const int _e1 = ni;
    for (m = 1; m <= _e1; ++m) {
      i = idx(m);
      if (bgmk(i)) {
        thrk(i) = thek(i);
      } else {
        if ((fdet_opt == 2)) {
          thrk(i) = ((thek(i) * (((1.0 + (c_virtual * qek(i))) - watldek(i)))) / (((1.0 + ((c_virtual * 0.5) * ((qpk(i) + qek(i))))) - watldpk(i))));
          qrk(i) = (0.5 * ((qpk(i) + qek(i))));
        } else {
          thrk(i) = ((thek(i) * (((1.0 + (c_virtual * qek(i))) - watldek(i)))) / (((1.0 + (c_virtual * qpk(i))) - watldpk(i))));
          qrk(i) = qpk(i);
        }
      }
      trk(i) = (thrk(i) * exk(i));
    } }
    qsat(ptr(qsrk), ptr(trk), ptr(pk), npnts);
    { const int _e2 = 3;
    for (j = 1; j <= _e2; ++j) {
      { const int _e3 = ni;
      for (m = 1; m <= _e3; ++m) {
        i = idx(m);
        if (bgmk(i)) {
          if (bwk(i)) {
            el = lc;
          } else {
            el = ls;
          }
          dqsdth = ((el * qsrk(i)) / ((((rv * exk(i)) * thrk(i)) * thrk(i))));
          thrk(i) = ((((thek(i) * (((1.0 + (c_virtual * qek(i))) - watldek(i)))) - ((thrk(i) * c_virtual) * ((qsrk(i) - (thrk(i) * dqsdth)))))) / (((1.0 + ((c_virtual * thrk(i)) * dqsdth)) - watldpk(i))));
          trk(i) = (thrk(i) * exk(i));
        }
      } }
      qsat(ptr(qsrk), ptr(trk), ptr(pk), npnts);
    } }
  }
  { const int _e4 = ni;
  for (m = 1; m <= _e4; ++m) {
    i = idx(m);
    if (bgmk(i)) {
      qrk(i) = qsrk(i);
    }
  } }
  return;
}

}  // namespace lfric::physics
