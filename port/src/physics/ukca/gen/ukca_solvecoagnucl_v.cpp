// ukca_solvecoagnucl_v (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_solvecoagnucl_v.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ukca_solvecoagnucl_v (ukca_solvecoagnucl_v.f90 lines 47-307)
void ukca_solvecoagnucl_v(int nv, lg* mask_p, double* a_p, double* b_p, double* c_p, double* nd_p, double dtz, double* deln_p) {
  V1<lg> mask{mask_p, 1};
  V1<double> a{a_p, 1};
  V1<double> b{b_p, 1};
  V1<double> c{c_p, 1};
  V1<double> nd{nd_p, 1};
  V1<double> deln{deln_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SOLVECOAGNUCL_V";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A1<int> ierr(1, nv);
  [[maybe_unused]] A1<lg> logic1(1, nv);
  [[maybe_unused]] A1<lg> logic2(1, nv);
  [[maybe_unused]] A1<lg> logic3(1, nv);
  [[maybe_unused]] A1<lg> logic1a(1, nv);
  [[maybe_unused]] A1<lg> logic1b(1, nv);
  [[maybe_unused]] A1<lg> logic1c(1, nv);
  [[maybe_unused]] A1<lg> logic1ca(1, nv);
  [[maybe_unused]] A1<lg> logic1cb(1, nv);
  [[maybe_unused]] A1<lg> logic2a(1, nv);
  [[maybe_unused]] A1<lg> logic2b(1, nv);
  [[maybe_unused]] A1<lg> logic1aok(1, nv);
  [[maybe_unused]] A1<lg> logic1aok2(1, nv);
  [[maybe_unused]] A1<double> ndnew(1, nv);
  [[maybe_unused]] A1<double> d(1, nv);
  [[maybe_unused]] A1<double> sqd(1, nv);
  [[maybe_unused]] A1<double> sqd_tms_dtz(1, nv);
  [[maybe_unused]] A1<double> term1(1, nv);
  [[maybe_unused]] A1<double> term2(1, nv);
  [[maybe_unused]] A1<double> term3(1, nv);
  [[maybe_unused]] A1<double> term4(1, nv);
  [[maybe_unused]] double eps_ab = uninit_value<double>();
  [[maybe_unused]] double eps_d = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  eps_ab = 1.0e-20;
  eps_d = (eps_ab * eps_ab);
  for (int _i1 = 1; _i1 <= nv; ++_i1)
    ierr(_i1) = 0;
  for (int _i2 = 1; _i2 <= nv; ++_i2)
    ndnew(_i2) = nd(_i2);
  for (int _i3 = 1; _i3 <= nv; ++_i3)
    d(_i3) = (((4.0 * a(_i3)) * c(_i3)) - (b(_i3) * b(_i3)));
  for (int _i4 = 1; _i4 <= nv; ++_i4)
    logic1(_i4) = (mask(_i4) && ((((a(_i4) > eps_ab)) || ((a(_i4) < (-eps_ab))))));
  for (int _i5 = 1; _i5 <= nv; ++_i5)
    logic2(_i5) = (mask(_i5) && ((((a(_i5) < eps_ab)) && ((a(_i5) > (-eps_ab))))));
  for (int _i6 = 1; _i6 <= nv; ++_i6)
    logic3(_i6) = ((((b(_i6) <= eps_ab)) && ((b(_i6) >= (-eps_ab)))));
  for (int _i7 = 1; _i7 <= nv; ++_i7)
    logic1a(_i7) = (logic1(_i7) && ((d(_i7) < (-eps_d))));
  for (int _i8 = 1; _i8 <= nv; ++_i8)
    logic1b(_i8) = (logic1(_i8) && ((d(_i8) > eps_d)));
  for (int _i9 = 1; _i9 <= nv; ++_i9)
    logic1c(_i9) = (logic1(_i9) && ((((d(_i9) <= eps_d)) && ((d(_i9) >= (-eps_d))))));
  for (int _i10 = 1; _i10 <= nv; ++_i10)
    logic1ca(_i10) = (logic1c(_i10) && ((!logic3(_i10))));
  for (int _i11 = 1; _i11 <= nv; ++_i11)
    logic1cb(_i11) = (logic1c(_i11) && (logic3(_i11)));
  for (int _i12 = 1; _i12 <= nv; ++_i12)
    logic2a(_i12) = (logic2(_i12) && ((!logic3(_i12))));
  for (int _i13 = 1; _i13 <= nv; ++_i13)
    logic2b(_i13) = (logic2(_i13) && logic3(_i13));
  for (int _i14 = 1; _i14 <= nv; ++_i14)
    if ((logic1a(_i14))) sqd(_i14) = std::sqrt((-d(_i14)));
  for (int _i15 = 1; _i15 <= nv; ++_i15)
    if ((logic1a(_i15))) term1(_i15) = ((((2.0 * a(_i15)) * nd(_i15)) + b(_i15)) + sqd(_i15));
  for (int _i16 = 1; _i16 <= nv; ++_i16)
    if ((logic1a(_i16))) term2(_i16) = ((((2.0 * a(_i16)) * nd(_i16)) + b(_i16)) - sqd(_i16));
  for (int _i17 = 1; _i17 <= nv; ++_i17)
    if ((logic1a(_i17))) term3(_i17) = (term1(_i17) / term2(_i17));
  for (int _i18 = 1; _i18 <= nv; ++_i18)
    if (!(logic1a(_i18))) term3(_i18) = 0.0e0;
  for (int _i19 = 1; _i19 <= nv; ++_i19)
    logic1aok(_i19) = (logic1a(_i19) && ((((term3(_i19) > eps_ab)) || ((term3(_i19) < (-eps_ab))))));
  { const int _e20 = nv;
  for (i = 1; i <= _e20; ++i) {
    if (logic1aok(i)) {
      sqd_tms_dtz(i) = (sqd(i) * dtz);
      if ((sqd_tms_dtz(i) > 50.0)) {
        sqd_tms_dtz(i) = 50.0;
      }
      term4(i) = (1.0 - (std::exp(sqd_tms_dtz(i)) / term3(i)));
    }
  } }
  { const int _e21 = nv;
  for (i = 1; i <= _e21; ++i) {
    if (logic1aok(i)) {
      if ((((term4(i) > eps_ab)) || ((term4(i) < (-eps_ab))))) {
        logic1aok2(i) = true;
      } else {
        logic1aok2(i) = false;
      }
    } else {
      logic1aok2(i) = false;
    }
  } }
  for (int _i22 = 1; _i22 <= nv; ++_i22)
    if ((logic1aok2(_i22))) ndnew(_i22) = (((((((2.0 * sqd(_i22)) / term4(_i22)) - b(_i22)) - sqd(_i22))) / 2.0) / a(_i22));
  for (int _i23 = 1; _i23 <= nv; ++_i23)
    if ((logic1b(_i23))) sqd(_i23) = std::sqrt(d(_i23));
  for (int _i24 = 1; _i24 <= nv; ++_i24)
    if ((logic1b(_i24))) term1(_i24) = (((((2.0 * a(_i24)) * nd(_i24)) + b(_i24))) / sqd(_i24));
  for (int _i25 = 1; _i25 <= nv; ++_i25)
    if ((logic1b(_i25))) term2(_i25) = (std::atan(term1(_i25)) + ((sqd(_i25) * dtz) / 2.0));
  for (int _i26 = 1; _i26 <= nv; ++_i26)
    if ((logic1b(_i26))) ndnew(_i26) = (((((sqd(_i26) * std::tan(term2(_i26))) - b(_i26))) / 2.0) / a(_i26));
  for (int _i27 = 1; _i27 <= nv; ++_i27)
    if ((logic1ca(_i27))) ierr(_i27) = 1;
  for (int _i28 = 1; _i28 <= nv; ++_i28)
    if ((logic1cb(_i28))) ndnew(_i28) = (1.0 / (((1.0 / nd(_i28)) - ((3.0 * a(_i28)) * dtz))));
  for (int _i29 = 1; _i29 <= nv; ++_i29)
    if ((logic2a(_i29))) term1(_i29) = std::exp((b(_i29) * dtz));
  for (int _i30 = 1; _i30 <= nv; ++_i30)
    if ((logic2a(_i30))) term2(_i30) = ((b(_i30) * nd(_i30)) + c(_i30));
  for (int _i31 = 1; _i31 <= nv; ++_i31)
    if ((logic2a(_i31))) ndnew(_i31) = ((((term1(_i31) * term2(_i31)) - c(_i31))) / b(_i31));
  for (int _i32 = 1; _i32 <= nv; ++_i32)
    if ((logic2b(_i32))) ndnew(_i32) = (nd(_i32) + (c(_i32) * dtz));
  for (int _i33 = 1; _i33 <= nv; ++_i33)
    deln(_i33) = 0.0;
  for (int _i34 = 1; _i34 <= nv; ++_i34)
    if ((mask(_i34))) deln(_i34) = (ndnew(_i34) - nd(_i34));
  if (([&]() { int _sum36 = 0; for (int _i35 = 1; _i35 <= nv; ++_i35)  _sum36 += (ierr(_i35)); return _sum36; }() > 0)) {
    throw std::runtime_error("ukca_solvecoagnucl_v: lines 288-302 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
