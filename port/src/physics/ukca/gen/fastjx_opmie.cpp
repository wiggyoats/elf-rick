// fastjx_opmie (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_opmie.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"
#include "physics/ukca/gen/fastjx_miesct.hpp"

namespace lfric::physics::uk {

// fastjx_opmie (fastjx_opmie.f90 lines 75-467)
void fastjx_opmie(double* dtaux_p, double* pomegax_p, double u0, double* rfl_p, double* amf2_p, int* jxtra_p, double* fjact_p, double* fjtop_p, double* fjbot_p, double* fsbot_p, double* fjflx_p, double* flxd_p, double* flxd0_p) {
  using fastjx_data::atau0;
  using fastjx_data::lpar;
  using fastjx_data::m2_;
  using fastjx_data::n_;
  using fastjx_data::w_;
  V2<double> dtaux{dtaux_p, 1, (((lpar + 1))), 1, (w_)};
  V3<double> pomegax{pomegax_p, 1, (8), 1, (((lpar + 1))), 1, (w_)};
  V1<double> rfl{rfl_p, 1};
  V2<double> amf2{amf2_p, 1, (((2 * ((lpar + 1))) + 1)), 1, (((2 * ((lpar + 1))) + 1))};
  V1<int> jxtra{jxtra_p, 1};
  V2<double> fjact{fjact_p, 1, (lpar), 1, (w_)};
  V1<double> fjtop{fjtop_p, 1};
  V1<double> fjbot{fjbot_p, 1};
  V1<double> fsbot{fsbot_p, 1};
  V2<double> fjflx{fjflx_p, 1, (lpar), 1, (w_)};
  V2<double> flxd{flxd_p, 1, (((lpar + 1))), 1, (w_)};
  V1<double> flxd0{flxd0_p, 1};
  const double point_five = 0.5e0;
  const double nada = 0.0e0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_OPMIE";
  [[maybe_unused]] A1<int> jndlev(1, lpar);
  [[maybe_unused]] A1<int> jnelev(1, ((lpar + 1)));
  [[maybe_unused]] A1<int> jaddlv(1, (((2 * ((lpar + 1)))) + 1));
  [[maybe_unused]] A1<int> jaddto(1, (((2 * ((lpar + 1)))) + 1));
  [[maybe_unused]] A1<int> l2lev(1, (((2 * ((lpar + 1)))) + 1));
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int l2 = uninit_value<int>();
  [[maybe_unused]] int l2l = uninit_value<int>();
  [[maybe_unused]] int l22 = uninit_value<int>();
  [[maybe_unused]] int lz = uninit_value<int>();
  [[maybe_unused]] int lzz = uninit_value<int>();
  [[maybe_unused]] int nd = uninit_value<int>();
  [[maybe_unused]] A2<double> dtau(1, (((lpar + 1)) + 1), 1, w_);
  [[maybe_unused]] A2<double> ttau(1, (((2 * ((lpar + 1)))) + 1), 1, w_);
  [[maybe_unused]] A2<double> ftau2(1, (((2 * ((lpar + 1)))) + 1), 1, w_);
  [[maybe_unused]] double ataua = uninit_value<double>();
  [[maybe_unused]] double atauz = uninit_value<double>();
  [[maybe_unused]] double xltau = uninit_value<double>();
  [[maybe_unused]] double taudn = uninit_value<double>();
  [[maybe_unused]] double tauup = uninit_value<double>();
  [[maybe_unused]] double dtauj = uninit_value<double>();
  [[maybe_unused]] double fjflx0 = uninit_value<double>();
  [[maybe_unused]] A1<double> taubtm(1, w_);
  [[maybe_unused]] A1<double> tautop(1, w_);
  [[maybe_unused]] A1<double> fbtm(1, w_);
  [[maybe_unused]] A1<double> ftop(1, w_);
  [[maybe_unused]] A1<double> zflux(1, w_);
  [[maybe_unused]] A1<double> dtau_k(1, (((lpar + 1)) + 1));
  [[maybe_unused]] A1<double> amf2_ll(1, ((2 * ((lpar + 1))) + 1));
  [[maybe_unused]] A1<double> pomega_up(1, m2_);
  [[maybe_unused]] A1<double> pomega_down(1, m2_);
  [[maybe_unused]] A2<double> pomega_k(1, m2_, 1, n_);
  [[maybe_unused]] A2<double> pomegaj_k(1, m2_, 1, (((2 * ((lpar + 1)))) + 1));
  [[maybe_unused]] A2<double> pomegax_k(1, 8, 1, ((lpar + 1)));
  [[maybe_unused]] A1<double> pomegab_k(1, m2_);
  [[maybe_unused]] A1<double> fjt(1, w_);
  [[maybe_unused]] A1<double> fjb(1, w_);
  [[maybe_unused]] A2<double> fj(1, n_, 1, w_);
  [[maybe_unused]] A2<double> fz(1, n_, 1, w_);
  [[maybe_unused]] A2<double> ztau(1, n_, 1, w_);
  [[maybe_unused]] A3<double> pomega(1, m2_, 1, n_, 1, w_);
  [[maybe_unused]] A2<double> flxd2(1, (2 * ((lpar + 1))), 1, w_);
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ((2 * ((lpar + 1)))); const int _s2 = 1;
  for (l2 = 1; _s2 > 0 ? l2 <= _e1 : l2 >= _e1; l2 += _s2) {
    jaddlv(l2) = jxtra(l2);
  } }
  jaddto((((2 * ((lpar + 1)))) + 1)) = 0;
  { const int _e3 = 1; const int _s4 = (-1);
  for (l2 = ((2 * ((lpar + 1)))); _s4 > 0 ? l2 <= _e3 : l2 >= _e3; l2 += _s4) {
    jaddto(l2) = (jaddto((l2 + 1)) + jaddlv(l2));
  } }
  l2lev(1) = 1;
  { const int _e5 = (((2 * ((lpar + 1)))) + 1);
  for (l2 = 2; l2 <= _e5; ++l2) {
    l2lev(l2) = ((l2lev((l2 - 1)) + 1) + jaddlv((l2 - 1)));
  } }
  { const int _e6 = lpar;
  for (l = 1; l <= _e6; ++l) {
    jndlev(l) = l2lev((2 * l));
    jnelev(l) = l2lev(((2 * l) + 1));
  } }
  jnelev((lpar + 1)) = 0;
  nd = (((2 * ((2 * ((lpar + 1))))) + (2 * jaddto(1))) + 1);
  if ((nd > n_)) {
    throw std::runtime_error("fastjx_opmie: lines 198-200 not ported (not run in the BOMEX reference)");
  }
  for (int _i8 = 1; _i8 <= w_; ++_i8)
    for (int _i7 = 1; _i7 <= n_; ++_i7)
      ztau(_i7, _i8) = nada;
  for (int _i10 = 1; _i10 <= w_; ++_i10)
    for (int _i9 = 1; _i9 <= n_; ++_i9)
      fz(_i9, _i10) = nada;
  { const int _e11 = w_;
  for (k = 1; k <= _e11; ++k) {
    for (int _i13 = 1; _i13 <= n_; ++_i13)
      for (int _i12 = 1; _i12 <= m2_; ++_i12)
        pomega_k(_i12, _i13) = nada;
    for (int _i15 = 1; _i15 <= ((lpar + 1)); ++_i15)
      for (int _i14 = 1; _i14 <= 8; ++_i14)
        pomegax_k(_i14, _i15) = pomegax(_i14, _i15, k);
    { const int _e16 = ((lpar + 1));
    for (l = 1; l <= _e16; ++l) {
      dtau(l, k) = dtaux(l, k);
    } }
    dtau((((lpar + 1)) + 1), k) = 0.0e0;
    for (int _i17 = 1; _i17 <= (((lpar + 1)) + 1); ++_i17)
      dtau_k(_i17) = (point_five * dtau(_i17, k));
    { const int _e18 = ((lpar + 1));
    for (l = 1; l <= _e18; ++l) {
      { const int _e19 = m2_;
      for (i = 1; i <= _e19; ++i) {
        pomegaj_k(i, l) = pomegax_k(i, l);
      } }
    } }
    for (int _i21 = 1; _i21 <= w_; ++_i21)
      for (int _i20 = 1; _i20 <= (((2 * ((lpar + 1)))) + 1); ++_i20)
        ftau2(_i20, _i21) = 0.0e0;
    for (int _i22 = 1; _i22 <= w_; ++_i22)
      ftau2((((2 * ((lpar + 1)))) + 1), _i22) = 1.0e0;
    { const int _e23 = ((2 * ((lpar + 1))) + 1);
    for (ll = 1; ll <= _e23; ++ll) {
      l = (((ll + 1)) / 2);
      if ((amf2(ll, ll) > 0.0e0)) {
        for (int _i24 = 1; _i24 <= ((2 * ((lpar + 1))) + 1); ++_i24)
          amf2_ll(_i24) = amf2(_i24, ll);
        xltau = 0.0e0;
        { const int _e25 = ((2 * ((lpar + 1))) + 1);
        for (ii = 1; ii <= _e25; ++ii) {
          i = (ii + 1);
          i = (i / 2);
          xltau = (xltau + (dtau_k(i) * amf2_ll(ii)));
        } }
        if ((xltau < 76.0e0)) {
          ftau2(ll, k) = std::exp((-xltau));
        }
      }
    } }
    for (int _i27 = 1; _i27 <= w_; ++_i27)
      for (int _i26 = 1; _i26 <= (2 * ((lpar + 1))); ++_i26)
        flxd2(_i26, _i27) = 0.0e0;
    { const int _e28 = (2 * ((lpar + 1)));
    for (ll = 1; ll <= _e28; ++ll) {
      if ((amf2(ll, ll) > 0.0e0)) {
        flxd2(ll, k) = (((ftau2((ll + 1), k) - ftau2(ll, k))) / amf2(ll, ll));
      }
    } }
    if ((amf2(1, 1) > 0.0e0)) {
      fsbot(k) = (ftau2(1, k) / amf2(1, 1));
    } else {
      fsbot(k) = 0.0e0;
    }
    { const int _e29 = (2 * ((lpar + 1))); const int _s30 = 2;
    for (ll = 2; _s30 > 0 ? ll <= _e29 : ll >= _e29; ll += _s30) {
      l = (ll / 2);
      flxd(l, k) = (flxd2(ll, k) + flxd2((ll - 1), k));
    } }
    flxd0(k) = 0.0e0;
    if ((amf2((2 * ((lpar + 1))), (2 * ((lpar + 1)))) > 0.0e0)) {
      { const int _e31 = ((lpar + 1));
      for (l = 1; l <= _e31; ++l) {
        flxd0(k) = (flxd0(k) + flxd(l, k));
      } }
    }
    ttau((((2 * ((lpar + 1)))) + 1), k) = 0.0e0;
    { const int _e32 = 1; const int _s33 = (-1);
    for (l2 = ((2 * ((lpar + 1)))); _s33 > 0 ? l2 <= _e32 : l2 >= _e32; l2 += _s33) {
      l = (((l2 + 1)) / 2);
      dtauj = (point_five * dtau(l, k));
      ttau(l2, k) = (ttau((l2 + 1), k) + dtauj);
    } }
    if ((fsbot(k) > 0.0e0)) {
      zflux(k) = ((fsbot(k) * rfl(k)) / ((1.0e0 + rfl(k))));
    } else {
      zflux(k) = 0.0e0;
    }
    { const int _e34 = 2; const int _s35 = (-2);
    for (l2 = ((2 * ((lpar + 1)))); _s35 > 0 ? l2 <= _e34 : l2 >= _e34; l2 += _s35) {
      l = (l2 / 2);
      { const int _e36 = m2_;
      for (i = 1; i <= _e36; ++i) {
        pomegaj_k(i, l2) = pomegaj_k(i, l);
      } }
    } }
    { const int _e37 = m2_;
    for (i = 1; i <= _e37; ++i) {
      pomegaj_k(i, (((2 * ((lpar + 1)))) + 1)) = pomegaj_k(i, ((2 * ((lpar + 1)))));
    } }
    { const int _e38 = (((2 * ((lpar + 1)))) - 1); const int _s39 = 2;
    for (l2 = 3; _s39 > 0 ? l2 <= _e38 : l2 >= _e38; l2 += _s39) {
      taudn = (ttau((l2 - 1), k) - ttau(l2, k));
      tauup = (ttau(l2, k) - ttau((l2 + 1), k));
      { const int _e40 = m2_;
      for (i = 1; i <= _e40; ++i) {
        pomegaj_k(i, l2) = ((((pomegaj_k(i, (l2 - 1)) * taudn) + (pomegaj_k(i, (l2 + 1)) * tauup))) / ((taudn + tauup)));
      } }
    } }
    { const int _e41 = (((2 * ((lpar + 1)))) + 1);
    for (l2 = 1; l2 <= _e41; ++l2) {
      l2l = l2lev(l2);
      lz = ((nd + 2) - (2 * l2l));
      ztau(lz, k) = ttau(l2, k);
      fz(lz, k) = ftau2(l2, k);
      { const int _e42 = m2_;
      for (i = 1; i <= _e42; ++i) {
        pomega_k(i, lz) = pomegaj_k(i, l2);
      } }
    } }
    { const int _e43 = ((2 * ((lpar + 1))));
    for (l2 = 1; l2 <= _e43; ++l2) {
      l2l = l2lev(l2);
      lz = ((nd + 2) - (2 * l2l));
      l22 = ((l2lev((l2 + 1)) - l2lev(l2)) - 1);
      if ((l22 > 0)) {
        taubtm(k) = ttau(l2, k);
        tautop(k) = ttau((l2 + 1), k);
        fbtm(k) = ftau2(l2, k);
        ftop(k) = ftau2((l2 + 1), k);
        { const int _e44 = m2_;
        for (i = 1; i <= _e44; ++i) {
          pomegab_k(i) = pomegaj_k(i, l2);
        } }
        atauz = std::exp((-(std::log((taubtm(k) / fmax2(tautop(k), atau0))) / static_cast<double>((l22 + 1)))));
        { const int _e45 = l22;
        for (l = 1; l <= _e45; ++l) {
          lzz = (lz - (2 * l));
          ztau(lzz, k) = (taubtm(k) * atauz);
          ataua = (((taubtm(k) - ztau(lzz, k))) / ((taubtm(k) - tautop(k))));
          if ((u0 > 0.02e0)) {
            fz(lzz, k) = (ftop(k) * std::exp((((tautop(k) - ztau(lzz, k))) / u0)));
          } else {
            if ((fbtm(k) < 1.0e-32)) {
              fz(lzz, k) = 0.0e0;
            } else {
              fz(lzz, k) = (fbtm(k) * frpow(((ftop(k) / fbtm(k))), ataua));
            }
          }
          { const int _e46 = m2_;
          for (i = 1; i <= _e46; ++i) {
            pomega_k(i, lzz) = (pomegab_k(i) + (ataua * ((pomegaj_k(i, (l2 + 1)) - pomegab_k(i)))));
          } }
          taubtm(k) = ztau(lzz, k);
          fbtm(k) = fz(lzz, k);
          { const int _e47 = m2_;
          for (i = 1; i <= _e47; ++i) {
            pomegab_k(i) = pomega_k(i, lzz);
          } }
        } }
      }
    } }
    { const int _e48 = (nd - 1); const int _s49 = 2;
    for (lz = 2; _s49 > 0 ? lz <= _e48 : lz >= _e48; lz += _s49) {
      ztau(lz, k) = (point_five * ((ztau((lz - 1), k) + ztau((lz + 1), k))));
      fz(lz, k) = std::sqrt((fz((lz - 1), k) * fz((lz + 1), k)));
      for (int _i50 = 1; _i50 <= m2_; ++_i50)
        pomega_up(_i50) = pomega_k(_i50, (lz + 1));
      for (int _i51 = 1; _i51 <= m2_; ++_i51)
        pomega_down(_i51) = pomega_k(_i51, (lz - 1));
      { const int _e52 = m2_;
      for (i = 1; i <= _e52; ++i) {
        pomega_k(i, lz) = (point_five * ((pomega_down(i) + pomega_up(i))));
      } }
    } }
    for (int _i54 = 1; _i54 <= n_; ++_i54)
      for (int _i53 = 1; _i53 <= m2_; ++_i53)
        pomega(_i53, _i54, k) = pomega_k(_i53, _i54);
  } }
  fastjx_miesct(ptr(fj), ptr(fjt), ptr(fjb), ptr(pomega), ptr(fz), ptr(ztau), ptr(zflux), ptr(rfl), u0, nd);
  { const int _e55 = w_;
  for (k = 1; k <= _e55; ++k) {
    { const int _e56 = lpar;
    for (l = 1; l <= _e56; ++l) {
      l2l = jndlev(l);
      lz = ((nd + 2) - (2 * l2l));
      fjact(l, k) = ((4.0e0 * fj(lz, k)) + fz(lz, k));
    } }
    { const int _e57 = lpar;
    for (l = 1; l <= _e57; ++l) {
      l2l = jnelev(l);
      lz = ((nd + 2) - (2 * l2l));
      fjflx0 = (((ztau((lz + 1), k) - ztau(lz, k))) / ((ztau((lz + 1), k) - ztau((lz - 1), k))));
      fjflx(l, k) = (4.0e0 * (((fj((lz - 1), k) * fjflx0) + (fj((lz + 1), k) * ((1.0e0 - fjflx0))))));
    } }
    fjtop(k) = fjt(k);
    fjbot(k) = fjb(k);
  } }
  return;
}

}  // namespace lfric::physics::uk
