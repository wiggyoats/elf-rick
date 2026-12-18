// asad_steady (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_steady.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_steady (asad_steady.f90 lines 81-334)
void asad_steady(int kl) {
  using asad_mod::deriv;
  using asad_mod::y;
  using asad_mod::rk;
  using asad_mod::peps;
  using asad_mod::nspi;
  using asad_mod::nssi;
  using asad_mod::nssrt;
  using asad_mod::nssrx;
  using asad_mod::nssri;
  using asad_mod::nsspt;
  using asad_mod::nsspi;
  using asad_mod::nsst;
  using asad_mod::nspo1d;
  using asad_mod::nspo3;
  using asad_mod::nspoh;
  using asad_mod::nspo3p;
  using asad_mod::nsph;
  using asad_mod::nuni;
  using asad_mod::nspho2;
  using asad_mod::nspno;
  using asad_mod::nspn;
  using asad_mod::nss_o3p;
  using asad_mod::nss_o1d;
  using asad_mod::nss_n;
  using asad_mod::nss_h;
  using asad_mod::o3p_in_ss;
  using asad_mod::n_in_ss;
  using asad_mod::h_in_ss;
  const int n_o3 = 1;
  const int n_oh = 2;
  const int n_ho2 = 3;
  const int n_no = 4;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_STEADY";
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] A1<double> ssnum(1, kl);
  [[maybe_unused]] A1<double> ssden(1, kl);
  [[maybe_unused]] A2<double> dssnum(1, kl, 1, 4);
  [[maybe_unused]] A2<double> dssden(1, kl, 1, 4);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i3 = deriv.lb(3); _i3 <= deriv.ub(3); ++_i3)
    for (int _i2 = deriv.lb(2); _i2 <= deriv.ub(2); ++_i2)
      for (int _i1 = deriv.lb(1); _i1 <= deriv.ub(1); ++_i1)
        deriv(_i1, _i2, _i3) = 1.0;
  { const int _e4 = nsst;
  for (ix = 1; ix <= _e4; ++ix) {
    for (int _i5 = 1; _i5 <= kl; ++_i5)
      ssnum(_i5) = 0.0;
    for (int _i6 = 1; _i6 <= kl; ++_i6)
      ssden(_i6) = 0.0;
    for (int _i8 = 1; _i8 <= 4; ++_i8)
      for (int _i7 = 1; _i7 <= kl; ++_i7)
        dssden(_i7, _i8) = 0.0;
    for (int _i10 = 1; _i10 <= 4; ++_i10)
      for (int _i9 = 1; _i9 <= kl; ++_i9)
        dssnum(_i9, _i10) = 0.0;
    { const int _e11 = nsspt(ix);
    for (jr = 1; jr <= _e11; ++jr) {
      i = nsspi(ix, jr);
      if ((i <= nuni)) {
        for (int _i12 = 1; _i12 <= kl; ++_i12)
          ssnum(_i12) = (ssnum(_i12) + (rk(_i12, i) * y(_i12, nspi(i, 1))));
        if ((((ix < 5)) && ((nspi(i, 1) == nspo3)))) {
          for (int _i13 = 1; _i13 <= kl; ++_i13)
            dssnum(_i13, n_o3) = (dssnum(_i13, n_o3) + rk(_i13, i));
        }
        if ((((ix < 5)) && ((nspi(i, 1) == nspno)))) {
          for (int _i14 = 1; _i14 <= kl; ++_i14)
            dssnum(_i14, n_no) = (dssnum(_i14, n_no) + rk(_i14, i));
        }
      } else {
        throw std::runtime_error("asad_steady: lines 156-223 not ported (not run in the BOMEX reference)");
      }
    } }
    { const int _e15 = nssrt(ix);
    for (jr = 1; jr <= _e15; ++jr) {
      i = nssri(ix, jr);
      j = nssrx(ix, jr);
      if ((i <= nuni)) {
        for (int _i16 = 1; _i16 <= kl; ++_i16)
          ssden(_i16) = (ssden(_i16) + rk(_i16, i));
      } else {
        for (int _i17 = 1; _i17 <= kl; ++_i17)
          ssden(_i17) = (ssden(_i17) + (rk(_i17, i) * y(_i17, nspi(i, j))));
        if ((ix < 5)) {
          if ((nspi(i, j) == nspo3)) {
            for (int _i18 = 1; _i18 <= kl; ++_i18)
              dssden(_i18, n_o3) = (dssden(_i18, n_o3) + rk(_i18, i));
          }
          if ((nspi(i, j) == nspoh)) {
            for (int _i19 = 1; _i19 <= kl; ++_i19)
              dssden(_i19, n_oh) = (dssden(_i19, n_oh) + rk(_i19, i));
          }
          if ((nspi(i, j) == nspho2)) {
            for (int _i20 = 1; _i20 <= kl; ++_i20)
              dssden(_i20, n_ho2) = (dssden(_i20, n_ho2) + rk(_i20, i));
          }
          if ((nspi(i, j) == nspno)) {
            for (int _i21 = 1; _i21 <= kl; ++_i21)
              dssden(_i21, n_no) = (dssden(_i21, n_no) + rk(_i21, i));
          }
        }
      }
    } }
    for (int _i22 = 1; _i22 <= kl; ++_i22)
      y(_i22, nssi(ix)) = (ssnum(_i22) / ssden(_i22));
    if ((ix < 5)) {
      { const int _e23 = 4;
      for (jr = 1; jr <= _e23; ++jr) {
        for (int _i24 = 1; _i24 <= kl; ++_i24)
          deriv(_i24, ix, jr) = ((((ssden(_i24) * dssnum(_i24, jr)) - (ssnum(_i24) * dssden(_i24, jr)))) / ((ssden(_i24) * ssden(_i24))));
      } }
    }
  } }
  for (int _i25 = 1; _i25 <= kl; ++_i25)
    if (((y(_i25, nspo1d) > peps))) deriv(_i25, nss_o1d, n_o3) = ((deriv(_i25, nss_o1d, n_o3) * y(_i25, nspo3)) / y(_i25, nspo1d));
  for (int _i26 = 1; _i26 <= kl; ++_i26)
    if (((y(_i26, nspo1d) > peps))) deriv(_i26, nss_o1d, n_oh) = ((deriv(_i26, nss_o1d, n_oh) * y(_i26, nspoh)) / y(_i26, nspo1d));
  for (int _i27 = 1; _i27 <= kl; ++_i27)
    if (((y(_i27, nspo1d) > peps))) deriv(_i27, nss_o1d, n_ho2) = ((deriv(_i27, nss_o1d, n_ho2) * y(_i27, nspho2)) / y(_i27, nspo1d));
  for (int _i28 = 1; _i28 <= kl; ++_i28)
    if (((y(_i28, nspo1d) > peps))) deriv(_i28, nss_o1d, n_no) = ((deriv(_i28, nss_o1d, n_no) * y(_i28, nspno)) / y(_i28, nspo1d));
  for (int _i29 = 1; _i29 <= kl; ++_i29)
    if (!((y(_i29, nspo1d) > peps))) deriv(_i29, nss_o1d, n_o3) = 1.0;
  for (int _i30 = 1; _i30 <= kl; ++_i30)
    if (!((y(_i30, nspo1d) > peps))) deriv(_i30, nss_o1d, n_oh) = 1.0;
  for (int _i31 = 1; _i31 <= kl; ++_i31)
    if (!((y(_i31, nspo1d) > peps))) deriv(_i31, nss_o1d, n_ho2) = 1.0;
  for (int _i32 = 1; _i32 <= kl; ++_i32)
    if (!((y(_i32, nspo1d) > peps))) deriv(_i32, nss_o1d, n_no) = 1.0;
  if (o3p_in_ss) {
    for (int _i33 = 1; _i33 <= kl; ++_i33)
      if (((y(_i33, nspo3p) > peps))) deriv(_i33, nss_o3p, n_o3) = ((deriv(_i33, nss_o3p, n_o3) * y(_i33, nspo3)) / y(_i33, nspo3p));
    for (int _i34 = 1; _i34 <= kl; ++_i34)
      if (((y(_i34, nspo3p) > peps))) deriv(_i34, nss_o3p, n_oh) = ((deriv(_i34, nss_o3p, n_oh) * y(_i34, nspoh)) / y(_i34, nspo3p));
    for (int _i35 = 1; _i35 <= kl; ++_i35)
      if (((y(_i35, nspo3p) > peps))) deriv(_i35, nss_o3p, n_ho2) = ((deriv(_i35, nss_o3p, n_ho2) * y(_i35, nspho2)) / y(_i35, nspo3p));
    for (int _i36 = 1; _i36 <= kl; ++_i36)
      if (((y(_i36, nspo3p) > peps))) deriv(_i36, nss_o3p, n_no) = ((deriv(_i36, nss_o3p, n_no) * y(_i36, nspno)) / y(_i36, nspo3p));
    for (int _i37 = 1; _i37 <= kl; ++_i37)
      if (!((y(_i37, nspo3p) > peps))) deriv(_i37, nss_o3p, n_o3) = 1.0;
    for (int _i38 = 1; _i38 <= kl; ++_i38)
      if (!((y(_i38, nspo3p) > peps))) deriv(_i38, nss_o3p, n_oh) = 1.0;
    for (int _i39 = 1; _i39 <= kl; ++_i39)
      if (!((y(_i39, nspo3p) > peps))) deriv(_i39, nss_o3p, n_ho2) = 1.0;
    for (int _i40 = 1; _i40 <= kl; ++_i40)
      if (!((y(_i40, nspo3p) > peps))) deriv(_i40, nss_o3p, n_no) = 1.0;
  }
  if (n_in_ss) {
    for (int _i41 = 1; _i41 <= kl; ++_i41)
      if (((y(_i41, nspn) > peps))) deriv(_i41, nss_n, n_o3) = ((deriv(_i41, nss_n, n_o3) * y(_i41, nspo3)) / y(_i41, nspn));
    for (int _i42 = 1; _i42 <= kl; ++_i42)
      if (((y(_i42, nspn) > peps))) deriv(_i42, nss_n, n_oh) = ((deriv(_i42, nss_n, n_oh) * y(_i42, nspoh)) / y(_i42, nspn));
    for (int _i43 = 1; _i43 <= kl; ++_i43)
      if (((y(_i43, nspn) > peps))) deriv(_i43, nss_n, n_ho2) = ((deriv(_i43, nss_n, n_ho2) * y(_i43, nspho2)) / y(_i43, nspn));
    for (int _i44 = 1; _i44 <= kl; ++_i44)
      if (((y(_i44, nspn) > peps))) deriv(_i44, nss_n, n_no) = ((deriv(_i44, nss_n, n_no) * y(_i44, nspno)) / y(_i44, nspn));
    for (int _i45 = 1; _i45 <= kl; ++_i45)
      if (!((y(_i45, nspn) > peps))) deriv(_i45, nss_n, n_o3) = 1.0;
    for (int _i46 = 1; _i46 <= kl; ++_i46)
      if (!((y(_i46, nspn) > peps))) deriv(_i46, nss_n, n_oh) = 1.0;
    for (int _i47 = 1; _i47 <= kl; ++_i47)
      if (!((y(_i47, nspn) > peps))) deriv(_i47, nss_n, n_ho2) = 1.0;
    for (int _i48 = 1; _i48 <= kl; ++_i48)
      if (!((y(_i48, nspn) > peps))) deriv(_i48, nss_n, n_no) = 1.0;
  }
  if (h_in_ss) {
    for (int _i49 = 1; _i49 <= kl; ++_i49)
      if (((y(_i49, nsph) > peps))) deriv(_i49, nss_h, n_o3) = ((deriv(_i49, nss_h, n_o3) * y(_i49, nspo3)) / y(_i49, nsph));
    for (int _i50 = 1; _i50 <= kl; ++_i50)
      if (((y(_i50, nsph) > peps))) deriv(_i50, nss_h, n_oh) = ((deriv(_i50, nss_h, n_oh) * y(_i50, nspoh)) / y(_i50, nsph));
    for (int _i51 = 1; _i51 <= kl; ++_i51)
      if (((y(_i51, nsph) > peps))) deriv(_i51, nss_h, n_ho2) = ((deriv(_i51, nss_h, n_ho2) * y(_i51, nspho2)) / y(_i51, nsph));
    for (int _i52 = 1; _i52 <= kl; ++_i52)
      if (((y(_i52, nsph) > peps))) deriv(_i52, nss_h, n_no) = ((deriv(_i52, nss_h, n_no) * y(_i52, nspno)) / y(_i52, nsph));
    for (int _i53 = 1; _i53 <= kl; ++_i53)
      if (!((y(_i53, nsph) > peps))) deriv(_i53, nss_h, n_o3) = 1.0;
    for (int _i54 = 1; _i54 <= kl; ++_i54)
      if (!((y(_i54, nsph) > peps))) deriv(_i54, nss_h, n_oh) = 1.0;
    for (int _i55 = 1; _i55 <= kl; ++_i55)
      if (!((y(_i55, nsph) > peps))) deriv(_i55, nss_h, n_ho2) = 1.0;
    for (int _i56 = 1; _i56 <= kl; ++_i56)
      if (!((y(_i56, nsph) > peps))) deriv(_i56, nss_h, n_no) = 1.0;
  }
  return;
}

}  // namespace lfric::physics::uk
