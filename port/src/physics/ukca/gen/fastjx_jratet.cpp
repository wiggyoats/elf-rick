// fastjx_jratet (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_jratet.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"

namespace lfric::physics::uk {

// fastjx_jratet (fastjx_jratet.f90 lines 77-322)
void fastjx_jratet(double* ppj_p, double* ttj_p, double* fff_p, double* valjl_p) {
  using fastjx_data::jpcl;
  using fastjx_data::njval;
  using fastjx_data::q1d;
  using fastjx_data::qqq;
  using fastjx_data::qo2;
  using fastjx_data::qo3;
  using fastjx_data::tqq;
  using fastjx_data::w_;
  using fastjx_data::x_;
  using fastjx_data::titlej;
  V1<double> ppj{ppj_p, 1};
  V1<double> ttj{ttj_p, 1};
  V2<double> fff{fff_p, 1, (w_), 1, (jpcl)};
  V2<double> valjl{valjl_p, 1, (jpcl), 1, (njval)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_JRATET";
  [[maybe_unused]] A1<double> valj(1, x_);
  [[maybe_unused]] A1<double> qo2tot(1, w_);
  [[maybe_unused]] A1<double> qo3tot(1, w_);
  [[maybe_unused]] A1<double> qo31dy(1, w_);
  [[maybe_unused]] double qo31d = uninit_value<double>();
  [[maybe_unused]] double qo3p = uninit_value<double>();
  [[maybe_unused]] double qqqt = uninit_value<double>();
  [[maybe_unused]] double tfact = uninit_value<double>();
  [[maybe_unused]] double tt = uninit_value<double>();
  [[maybe_unused]] double pp = uninit_value<double>();
  [[maybe_unused]] double dd = uninit_value<double>();
  [[maybe_unused]] double tt200 = uninit_value<double>();
  [[maybe_unused]] double tfaca = uninit_value<double>();
  [[maybe_unused]] double tfac0 = uninit_value<double>();
  [[maybe_unused]] double tfac1 = uninit_value<double>();
  [[maybe_unused]] double tfac2 = uninit_value<double>();
  [[maybe_unused]] double qqqa = uninit_value<double>();
  [[maybe_unused]] double qq2 = uninit_value<double>();
  [[maybe_unused]] double qq1a = uninit_value<double>();
  [[maybe_unused]] double qq1b = uninit_value<double>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int iv = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpcl;
  for (l = 1; l <= _e1; ++l) {
    tt = ttj(l);
    if ((l == 1)) {
      pp = ppj(1);
    } else {
      pp = (((ppj(l) + ppj((l + 1)))) * 0.5e0);
    }
    dd = ((7.24e18 * pp) / tt);
    { const int _e2 = njval;
    for (j = 1; j <= _e2; ++j) {
      valj(j) = 0.0e0;
    } }
    if ((tt <= tqq(2, 1))) {
      if ((tt <= tqq(1, 1))) {
        tfact = 0.0e0;
      } else {
        tfact = (((tt - tqq(1, 1))) / ((tqq(2, 1) - tqq(1, 1))));
      }
      { const int _e3 = w_;
      for (k = 1; k <= _e3; ++k) {
        qo2tot(k) = (qo2(k, 1) + (((qo2(k, 2) - qo2(k, 1))) * tfact));
      } }
    } else {
      if ((tt >= tqq(3, 1))) {
        tfact = 1.0e0;
      } else {
        tfact = (((tt - tqq(2, 1))) / ((tqq(3, 1) - tqq(2, 1))));
      }
      { const int _e4 = w_;
      for (k = 1; k <= _e4; ++k) {
        qo2tot(k) = (qo2(k, 2) + (((qo2(k, 3) - qo2(k, 2))) * tfact));
      } }
    }
    if ((tt <= tqq(2, 2))) {
      if ((tt <= tqq(1, 2))) {
        tfact = 0.0e0;
      } else {
        tfact = (((tt - tqq(1, 2))) / ((tqq(2, 2) - tqq(1, 2))));
      }
      { const int _e5 = w_;
      for (k = 1; k <= _e5; ++k) {
        qo3tot(k) = (qo3(k, 1) + (((qo3(k, 2) - qo3(k, 1))) * tfact));
      } }
    } else {
      if ((tt >= tqq(3, 2))) {
        tfact = 1.0e0;
      } else {
        tfact = (((tt - tqq(2, 2))) / ((tqq(3, 2) - tqq(2, 2))));
      }
      { const int _e6 = w_;
      for (k = 1; k <= _e6; ++k) {
        qo3tot(k) = (qo3(k, 2) + (((qo3(k, 3) - qo3(k, 2))) * tfact));
      } }
    }
    if ((tt <= tqq(2, 3))) {
      if ((tt <= tqq(1, 3))) {
        tfact = 0.0e0;
      } else {
        tfact = (((tt - tqq(1, 3))) / ((tqq(2, 3) - tqq(1, 3))));
      }
      { const int _e7 = w_;
      for (k = 1; k <= _e7; ++k) {
        qo31dy(k) = (q1d(k, 1) + (((q1d(k, 2) - q1d(k, 1))) * tfact));
      } }
    } else {
      if ((tt >= tqq(3, 3))) {
        tfact = 1.0e0;
      } else {
        tfact = (((tt - tqq(2, 3))) / ((tqq(3, 3) - tqq(2, 3))));
      }
      { const int _e8 = w_;
      for (k = 1; k <= _e8; ++k) {
        qo31dy(k) = (q1d(k, 2) + (((q1d(k, 3) - q1d(k, 2))) * tfact));
      } }
    }
    { const int _e9 = w_;
    for (k = 1; k <= _e9; ++k) {
      qo31d = (qo31dy(k) * qo3tot(k));
      qo3p = (((1 - qo31dy(k))) * qo3tot(k));
      valj(1) = (valj(1) + (qo2tot(k) * fff(k, l)));
      valj(2) = (valj(2) + (qo3p * fff(k, l)));
      valj(3) = (valj(3) + (qo31d * fff(k, l)));
    } }
    { const int _e10 = njval;
    for (j = 4; j <= _e10; ++j) {
      if ((tqq(2, j) > tqq(1, j))) {
        tfact = fmax2(0.0, fmin2(1.0, (((tt - tqq(1, j))) / ((tqq(2, j) - tqq(1, j))))));
      } else {
        tfact = 0.0e0;
      }
      { const int _e11 = w_;
      for (k = 1; k <= _e11; ++k) {
        qqqt = (qqq(k, 1, j) + (((qqq(k, 2, j) - qqq(k, 1, j))) * tfact));
        valj(j) = (valj(j) + (qqqt * fff(k, l)));
      } }
      if ((fstreq(std::string(titlej(j)), std::string("jmkal")))) {
        valj(j) = (1 / ((((1 / valj(j))) + (4.12e-3 * pp))));
      }
    } }
    if ((fstreq(std::string(titlej(njval)), std::string("jaceto")))) {
      valj(njval) = 0.0;
      iv = njval;
      tfaca = (((tt - tqq(1, iv))) / ((tqq(2, iv) - tqq(1, iv))));
      tfaca = fmax2(0.0, fmin2(1.0, tfaca));
      iv = (njval + 1);
      tfac0 = fipow(((((tt - tqq(1, iv))) / ((tqq(2, iv) - tqq(1, iv))))), 2);
      if ((tt < tqq(1, iv))) {
        tfac0 = (((tt - 210.0e0)) / ((tqq(1, iv) - 210.0e0)));
      }
      tfac0 = fmax2(0.0, fmin2(1.0, tfac0));
      iv = (njval + 2);
      tt200 = fmin2(300.0, fmax2(200.0, tt));
      tfac1 = (((tt200 - tqq(1, iv))) / ((tqq(2, iv) - tqq(1, iv))));
      iv = (njval + 3);
      tfac2 = (((tt200 - tqq(1, iv))) / ((tqq(2, iv) - tqq(1, iv))));
      { const int _e12 = w_;
      for (k = 1; k <= _e12; ++k) {
        iv = njval;
        qqqa = (qqq(k, 1, iv) + (((qqq(k, 2, iv) - qqq(k, 1, iv))) * tfaca));
        iv = njval;
        qq2 = (qqq(k, 1, iv) + (((qqq(k, 2, iv) - qqq(k, 1, iv))) * tfac0));
        if ((tt < tqq(1, iv))) {
          qq2 = (qqq(k, 1, iv) * tfac0);
        }
        iv = (njval + 2);
        qq1a = (qqq(k, 1, iv) + (((qqq(k, 2, iv) - qqq(k, 1, iv))) * tfac1));
        iv = (njval + 3);
        qq1b = (qqq(k, 1, iv) + (((qqq(k, 2, iv) - qqq(k, 1, iv))) * tfac2));
        qq1b = (qq1b * 4.0e-20);
        valj(njval) = (valj(njval) + (((fff(k, l) * qqqa) * ((1.0e0 - qq2))) / ((qq1a + (qq1b * dd)))));
      } }
    }
    { const int _e13 = njval;
    for (j = 1; j <= _e13; ++j) {
      valjl(l, j) = valj(j);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
