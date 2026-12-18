// fastjx_miesct (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_miesct.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"

namespace lfric::physics::uk {

// fastjx_miesct (fastjx_miesct.f90 lines 93-799)
void fastjx_miesct(double* fj_p, double* fjt_p, double* fjb_p, double* pomega_p, double* fz_p, double* ztau_p, double* zflux_p, double* rfl_p, double u0, int nd) {
  using fastjx_data::w_;
  using fastjx_data::m_;
  using fastjx_data::m2_;
  using fastjx_data::n_;
  using fastjx_data::emu;
  V2<double> fj{fj_p, 1, (n_), 1, (w_)};
  V1<double> fjt{fjt_p, 1};
  V1<double> fjb{fjb_p, 1};
  V3<double> pomega{pomega_p, 1, (m2_), 1, (n_), 1, (w_)};
  V2<double> fz{fz_p, 1, (n_), 1, (w_)};
  V2<double> ztau{ztau_p, 1, (n_), 1, (w_)};
  V1<double> zflux{zflux_p, 1};
  V1<double> rfl{rfl_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_MIESCT";
  [[maybe_unused]] A2<double> pm(1, m_, 1, m2_);
  [[maybe_unused]] A1<double> pm0(1, m2_);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int im = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = m_;
  for (i = 1; i <= _e1; ++i) {
    legnd0(emu(i), ptr(pm0), m2_);
    { const int _e2 = m2_;
    for (im = 1; im <= _e2; ++im) {
      pm(i, im) = pm0(im);
    } }
  } }
  legnd0((-u0), ptr(pm0), m2_);
  { const int _e3 = m2_;
  for (im = 1; im <= _e3; ++im) {
    pm0(im) = (0.25e0 * pm0(im));
  } }
  blkslv(ptr(fj), ptr(pomega), ptr(fz), ptr(ztau), ptr(zflux), ptr(rfl), ptr(pm), ptr(pm0), ptr(fjt), ptr(fjb), nd);
  return;
}

// legnd0 (fastjx_miesct.f90 lines 160-191)
void legnd0(double x, double* pl_p, int n) {
  V1<double> pl{pl_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "LEGND0";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double den = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  pl(1) = 1.0e0;
  pl(2) = x;
  { const int _e1 = n;
  for (i = 3; i <= _e1; ++i) {
    den = ((i - 1));
    pl(i) = (((pl((i - 1)) * x) * ((2.0e0 - (1.0 / den)))) - (pl((i - 2)) * ((1.0e0 - (1.0e0 / den)))));
  } }
  return;
}

// blkslv (fastjx_miesct.f90 lines 200-381)
void blkslv(double* fj_p, double* pomega_p, double* fz_p, double* ztau_p, double* zflux_p, double* rfl_p, double* pm_p, double* pm0_p, double* fjtop_p, double* fjbot_p, int nd) {
  using fastjx_data::w_;
  using fastjx_data::m_;
  using fastjx_data::m2_;
  using fastjx_data::n_;
  using fastjx_data::emu;
  using fastjx_data::wt;
  V2<double> fj{fj_p, 1, (n_), 1, (w_)};
  V3<double> pomega{pomega_p, 1, (m2_), 1, (n_), 1, (w_)};
  V2<double> fz{fz_p, 1, (n_), 1, (w_)};
  V2<double> ztau{ztau_p, 1, (n_), 1, (w_)};
  V1<double> zflux{zflux_p, 1};
  V1<double> rfl{rfl_p, 1};
  V2<double> pm{pm_p, 1, (m_), 1, (m2_)};
  V1<double> pm0{pm0_p, 1};
  V1<double> fjtop{fjtop_p, 1};
  V1<double> fjbot{fjbot_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "BLKSLV";
  [[maybe_unused]] A3<double> a(1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A3<double> c(1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A3<double> h(1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A3<double> rr(1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A4<double> b(1, m_, 1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A4<double> aa(1, m_, 1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A4<double> cc(1, m_, 1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A4<double> dd(1, m_, 1, m_, 1, n_, 1, w_);
  [[maybe_unused]] A3<double> e(1, m_, 1, m_, 1, w_);
  [[maybe_unused]] A3<double> f(1, m_, 1, m_, 1, w_);
  [[maybe_unused]] double sumb = uninit_value<double>();
  [[maybe_unused]] double sumbx = uninit_value<double>();
  [[maybe_unused]] double sumt = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = w_;
  for (k = 1; k <= _e1; ++k) {
    gen_id(&pomega(1, 1, k), &fz(1, k), &ztau(1, k), zflux(k), rfl(k), ptr(pm), ptr(pm0), &b(1, 1, 1, k), &cc(1, 1, 1, k), &aa(1, 1, 1, k), &a(1, 1, k), &h(1, 1, k), &c(1, 1, k), nd);
  } }
  { const int _e2 = w_;
  for (k = 1; k <= _e2; ++k) {
    { const int _e3 = m_;
    for (j = 1; j <= _e3; ++j) {
      { const int _e4 = m_;
      for (i = 1; i <= _e4; ++i) {
        f(i, j, k) = b(i, j, 1, k);
      } }
    } }
  } }
  matinw(ptr(f), ptr(e));
  { const int _e5 = w_;
  for (k = 1; k <= _e5; ++k) {
    { const int _e6 = m_;
    for (j = 1; j <= _e6; ++j) {
      { const int _e7 = m_;
      for (i = 1; i <= _e7; ++i) {
        dd(i, j, 1, k) = ((((-(e(i, 1, k) * cc(1, j, 1, k))) - (e(i, 2, k) * cc(2, j, 1, k))) - (e(i, 3, k) * cc(3, j, 1, k))) - (e(i, 4, k) * cc(4, j, 1, k)));
      } }
      rr(j, 1, k) = ((((e(j, 1, k) * h(1, 1, k)) + (e(j, 2, k) * h(2, 1, k))) + (e(j, 3, k) * h(3, 1, k))) + (e(j, 4, k) * h(4, 1, k)));
    } }
  } }
  { const int _e8 = (nd - 1);
  for (l = 2; l <= _e8; ++l) {
    { const int _e9 = w_;
    for (k = 1; k <= _e9; ++k) {
      { const int _e10 = m_;
      for (j = 1; j <= _e10; ++j) {
        { const int _e11 = m_;
        for (i = 1; i <= _e11; ++i) {
          b(i, j, l, k) = (b(i, j, l, k) + (a(i, l, k) * dd(i, j, (l - 1), k)));
        } }
        h(j, l, k) = (h(j, l, k) - (a(j, l, k) * rr(j, (l - 1), k)));
      } }
      { const int _e12 = m_;
      for (j = 1; j <= _e12; ++j) {
        { const int _e13 = m_;
        for (i = 1; i <= _e13; ++i) {
          f(i, j, k) = b(i, j, l, k);
        } }
      } }
    } }
    matinw(ptr(f), ptr(e));
    { const int _e14 = w_;
    for (k = 1; k <= _e14; ++k) {
      { const int _e15 = m_;
      for (j = 1; j <= _e15; ++j) {
        { const int _e16 = m_;
        for (i = 1; i <= _e16; ++i) {
          dd(i, j, l, k) = (-(e(i, j, k) * c(j, l, k)));
        } }
        rr(j, l, k) = ((((e(j, 1, k) * h(1, l, k)) + (e(j, 2, k) * h(2, l, k))) + (e(j, 3, k) * h(3, l, k))) + (e(j, 4, k) * h(4, l, k)));
      } }
    } }
  } }
  l = nd;
  { const int _e17 = w_;
  for (k = 1; k <= _e17; ++k) {
    { const int _e18 = m_;
    for (j = 1; j <= _e18; ++j) {
      { const int _e19 = m_;
      for (i = 1; i <= _e19; ++i) {
        b(i, j, l, k) = ((((b(i, j, l, k) + (aa(i, 1, l, k) * dd(1, j, (l - 1), k))) + (aa(i, 2, l, k) * dd(2, j, (l - 1), k))) + (aa(i, 3, l, k) * dd(3, j, (l - 1), k))) + (aa(i, 4, l, k) * dd(4, j, (l - 1), k)));
      } }
      h(j, l, k) = ((((h(j, l, k) - (aa(j, 1, l, k) * rr(1, (l - 1), k))) - (aa(j, 2, l, k) * rr(2, (l - 1), k))) - (aa(j, 3, l, k) * rr(3, (l - 1), k))) - (aa(j, 4, l, k) * rr(4, (l - 1), k)));
    } }
    { const int _e20 = m_;
    for (j = 1; j <= _e20; ++j) {
      { const int _e21 = m_;
      for (i = 1; i <= _e21; ++i) {
        f(i, j, k) = b(i, j, l, k);
      } }
    } }
  } }
  matinw(ptr(f), ptr(e));
  { const int _e22 = w_;
  for (k = 1; k <= _e22; ++k) {
    { const int _e23 = m_;
    for (j = 1; j <= _e23; ++j) {
      rr(j, l, k) = ((((e(j, 1, k) * h(1, l, k)) + (e(j, 2, k) * h(2, l, k))) + (e(j, 3, k) * h(3, l, k))) + (e(j, 4, k) * h(4, l, k)));
    } }
  } }
  { const int _e24 = 1; const int _s25 = (-1);
  for (l = (nd - 1); _s25 > 0 ? l <= _e24 : l >= _e24; l += _s25) {
    { const int _e26 = w_;
    for (k = 1; k <= _e26; ++k) {
      { const int _e27 = m_;
      for (j = 1; j <= _e27; ++j) {
        rr(j, l, k) = ((((rr(j, l, k) + (dd(j, 1, l, k) * rr(1, (l + 1), k))) + (dd(j, 2, l, k) * rr(2, (l + 1), k))) + (dd(j, 3, l, k) * rr(3, (l + 1), k))) + (dd(j, 4, l, k) * rr(4, (l + 1), k)));
      } }
    } }
  } }
  for (int _i29 = 1; _i29 <= w_; ++_i29)
    for (int _i28 = 1; _i28 <= n_; ++_i28)
      fj(_i28, _i29) = 0.0e0;
  { const int _e30 = nd; const int _s31 = 2;
  for (l = 1; _s31 > 0 ? l <= _e30 : l >= _e30; l += _s31) {
    { const int _e32 = w_;
    for (k = 1; k <= _e32; ++k) {
      fj(l, k) = ((((rr(1, l, k) * wt(1)) + (rr(2, l, k) * wt(2))) + (rr(3, l, k) * wt(3))) + (rr(4, l, k) * wt(4)));
    } }
  } }
  { const int _e33 = nd; const int _s34 = 2;
  for (l = 2; _s34 > 0 ? l <= _e33 : l >= _e33; l += _s34) {
    { const int _e35 = w_;
    for (k = 1; k <= _e35; ++k) {
      fj(l, k) = (((((rr(1, l, k) * wt(1)) * emu(1)) + ((rr(2, l, k) * wt(2)) * emu(2))) + ((rr(3, l, k) * wt(3)) * emu(3))) + ((rr(4, l, k) * wt(4)) * emu(4)));
    } }
  } }
  { const int _e36 = w_;
  for (k = 1; k <= _e36; ++k) {
    sumt = (((((rr(1, 1, k) * wt(1)) * emu(1)) + ((rr(2, 1, k) * wt(2)) * emu(2))) + ((rr(3, 1, k) * wt(3)) * emu(3))) + ((rr(4, 1, k) * wt(4)) * emu(4)));
    sumb = (((((rr(1, nd, k) * wt(1)) * emu(1)) + ((rr(2, nd, k) * wt(2)) * emu(2))) + ((rr(3, nd, k) * wt(3)) * emu(3))) + ((rr(4, nd, k) * wt(4)) * emu(4)));
    sumbx = ((((4.0e0 * sumb) * rfl(k)) / ((1.0e0 + rfl(k)))) + zflux(k));
    fjtop(k) = (4.0e0 * sumt);
    fjbot(k) = ((4.0e0 * sumb) - sumbx);
  } }
  return;
}

// gen_id (fastjx_miesct.f90 lines 389-710)
void gen_id(double* pomega_p, double* fz_p, double* ztau_p, double zflux, double rfl, double* pm_p, double* pm0_p, double* b_p, double* cc_p, double* aa_p, double* a_p, double* h_p, double* c_p, int nd) {
  using fastjx_data::m_;
  using fastjx_data::m2_;
  using fastjx_data::n_;
  using fastjx_data::emu;
  using fastjx_data::wt;
  V2<double> pomega{pomega_p, 1, (m2_), 1, (n_)};
  V1<double> fz{fz_p, 1};
  V1<double> ztau{ztau_p, 1};
  V2<double> pm{pm_p, 1, (m_), 1, (m2_)};
  V1<double> pm0{pm0_p, 1};
  V3<double> b{b_p, 1, (m_), 1, (m_), 1, (n_)};
  V3<double> cc{cc_p, 1, (m_), 1, (m_), 1, (n_)};
  V3<double> aa{aa_p, 1, (m_), 1, (m_), 1, (n_)};
  V2<double> a{a_p, 1, (m_), 1, (n_)};
  V2<double> h{h_p, 1, (m_), 1, (n_)};
  V2<double> c{c_p, 1, (m_), 1, (n_)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "GEN_ID";
  [[maybe_unused]] A2<double> s(1, m_, 1, m_);
  [[maybe_unused]] A2<double> t(1, m_, 1, m_);
  [[maybe_unused]] A2<double> u(1, m_, 1, m_);
  [[maybe_unused]] A2<double> v(1, m_, 1, m_);
  [[maybe_unused]] A2<double> w(1, m_, 1, m_);
  [[maybe_unused]] double sum0 = uninit_value<double>();
  [[maybe_unused]] double sum1 = uninit_value<double>();
  [[maybe_unused]] double sum2 = uninit_value<double>();
  [[maybe_unused]] double sum3 = uninit_value<double>();
  [[maybe_unused]] double deltau = uninit_value<double>();
  [[maybe_unused]] double d1 = uninit_value<double>();
  [[maybe_unused]] double d2 = uninit_value<double>();
  [[maybe_unused]] double surfac = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l1 = uninit_value<int>();
  [[maybe_unused]] int l2 = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  l1 = 1;
  l2 = 2;
  { const int _e1 = m_;
  for (i = 1; i <= _e1; ++i) {
    sum0 = (((((pomega(1, l1) * pm(i, 1)) * pm0(1)) + ((pomega(3, l1) * pm(i, 3)) * pm0(3))) + ((pomega(5, l1) * pm(i, 5)) * pm0(5))) + ((pomega(7, l1) * pm(i, 7)) * pm0(7)));
    sum2 = (((((pomega(1, l2) * pm(i, 1)) * pm0(1)) + ((pomega(3, l2) * pm(i, 3)) * pm0(3))) + ((pomega(5, l2) * pm(i, 5)) * pm0(5))) + ((pomega(7, l2) * pm(i, 7)) * pm0(7)));
    sum1 = (((((pomega(2, l1) * pm(i, 2)) * pm0(2)) + ((pomega(4, l1) * pm(i, 4)) * pm0(4))) + ((pomega(6, l1) * pm(i, 6)) * pm0(6))) + ((pomega(8, l1) * pm(i, 8)) * pm0(8)));
    sum3 = (((((pomega(2, l2) * pm(i, 2)) * pm0(2)) + ((pomega(4, l2) * pm(i, 4)) * pm0(4))) + ((pomega(6, l2) * pm(i, 6)) * pm0(6))) + ((pomega(8, l2) * pm(i, 8)) * pm0(8)));
    h(i, l1) = (0.5e0 * (((sum0 * fz(l1)) + (sum2 * fz(l2)))));
    a(i, l1) = (0.5e0 * (((sum1 * fz(l1)) + (sum3 * fz(l2)))));
  } }
  { const int _e2 = m_;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = i;
    for (j = 1; j <= _e3; ++j) {
      sum0 = (((((pomega(1, l1) * pm(i, 1)) * pm(j, 1)) + ((pomega(3, l1) * pm(i, 3)) * pm(j, 3))) + ((pomega(5, l1) * pm(i, 5)) * pm(j, 5))) + ((pomega(7, l1) * pm(i, 7)) * pm(j, 7)));
      sum2 = (((((pomega(1, l2) * pm(i, 1)) * pm(j, 1)) + ((pomega(3, l2) * pm(i, 3)) * pm(j, 3))) + ((pomega(5, l2) * pm(i, 5)) * pm(j, 5))) + ((pomega(7, l2) * pm(i, 7)) * pm(j, 7)));
      sum1 = (((((pomega(2, l1) * pm(i, 2)) * pm(j, 2)) + ((pomega(4, l1) * pm(i, 4)) * pm(j, 4))) + ((pomega(6, l1) * pm(i, 6)) * pm(j, 6))) + ((pomega(8, l1) * pm(i, 8)) * pm(j, 8)));
      sum3 = (((((pomega(2, l2) * pm(i, 2)) * pm(j, 2)) + ((pomega(4, l2) * pm(i, 4)) * pm(j, 4))) + ((pomega(6, l2) * pm(i, 6)) * pm(j, 6))) + ((pomega(8, l2) * pm(i, 8)) * pm(j, 8)));
      s(i, j) = (-(sum2 * wt(j)));
      s(j, i) = (-(sum2 * wt(i)));
      t(i, j) = (-(sum1 * wt(j)));
      t(j, i) = (-(sum1 * wt(i)));
      v(i, j) = (-(sum3 * wt(j)));
      v(j, i) = (-(sum3 * wt(i)));
      b(i, j, l1) = (-((0.5e0 * ((sum0 + sum2))) * wt(j)));
      b(j, i, l1) = (-((0.5e0 * ((sum0 + sum2))) * wt(i)));
    } }
  } }
  { const int _e4 = m_;
  for (i = 1; i <= _e4; ++i) {
    s(i, i) = (s(i, i) + 1.0e0);
    t(i, i) = (t(i, i) + 1.0e0);
    v(i, i) = (v(i, i) + 1.0e0);
    b(i, i, l1) = (b(i, i, l1) + 1.0e0);
    c(i, l1) = (((((s(i, 1) * a(1, l1)) / emu(1)) + ((s(i, 2) * a(2, l1)) / emu(2))) + ((s(i, 3) * a(3, l1)) / emu(3))) + ((s(i, 4) * a(4, l1)) / emu(4)));
  } }
  { const int _e5 = m_;
  for (i = 1; i <= _e5; ++i) {
    { const int _e6 = m_;
    for (j = 1; j <= _e6; ++j) {
      w(j, i) = (((((s(j, 1) * t(1, i)) / emu(1)) + ((s(j, 2) * t(2, i)) / emu(2))) + ((s(j, 3) * t(3, i)) / emu(3))) + ((s(j, 4) * t(4, i)) / emu(4)));
      u(j, i) = (((((s(j, 1) * v(1, i)) / emu(1)) + ((s(j, 2) * v(2, i)) / emu(2))) + ((s(j, 3) * v(3, i)) / emu(3))) + ((s(j, 4) * v(4, i)) / emu(4)));
    } }
  } }
  deltau = (ztau(l2) - ztau(l1));
  d2 = (0.25e0 * deltau);
  { const int _e7 = m_;
  for (i = 1; i <= _e7; ++i) {
    { const int _e8 = m_;
    for (j = 1; j <= _e8; ++j) {
      b(i, j, l1) = (b(i, j, l1) + (d2 * w(i, j)));
      cc(i, j, l1) = (d2 * u(i, j));
    } }
    h(i, l1) = (h(i, l1) + ((2.0e0 * d2) * c(i, l1)));
    a(i, l1) = 0.0e0;
  } }
  { const int _e9 = m_;
  for (i = 1; i <= _e9; ++i) {
    d1 = (emu(i) / deltau);
    b(i, i, l1) = (b(i, i, l1) + d1);
    cc(i, i, l1) = (cc(i, i, l1) - d1);
  } }
  { const int _e10 = (nd - 1); const int _s11 = 2;
  for (ll = 2; _s11 > 0 ? ll <= _e10 : ll >= _e10; ll += _s11) {
    deltau = (ztau((ll + 1)) - ztau((ll - 1)));
    { const int _e12 = m_;
    for (i = 1; i <= _e12; ++i) {
      a(i, ll) = (emu(i) / deltau);
      c(i, ll) = (-a(i, ll));
      h(i, ll) = (fz(ll) * ((((((pomega(2, ll) * pm(i, 2)) * pm0(2)) + ((pomega(4, ll) * pm(i, 4)) * pm0(4))) + ((pomega(6, ll) * pm(i, 6)) * pm0(6))) + ((pomega(8, ll) * pm(i, 8)) * pm0(8)))));
    } }
    { const int _e13 = m_;
    for (i = 1; i <= _e13; ++i) {
      { const int _e14 = i;
      for (j = 1; j <= _e14; ++j) {
        sum0 = (((((pomega(2, ll) * pm(i, 2)) * pm(j, 2)) + ((pomega(4, ll) * pm(i, 4)) * pm(j, 4))) + ((pomega(6, ll) * pm(i, 6)) * pm(j, 6))) + ((pomega(8, ll) * pm(i, 8)) * pm(j, 8)));
        b(i, j, ll) = (-(sum0 * wt(j)));
        b(j, i, ll) = (-(sum0 * wt(i)));
      } }
    } }
    { const int _e15 = m_;
    for (i = 1; i <= _e15; ++i) {
      b(i, i, ll) = (b(i, i, ll) + 1.0e0);
    } }
  } }
  { const int _e16 = (nd - 2); const int _s17 = 2;
  for (ll = 3; _s17 > 0 ? ll <= _e16 : ll >= _e16; ll += _s17) {
    deltau = (ztau((ll + 1)) - ztau((ll - 1)));
    { const int _e18 = m_;
    for (i = 1; i <= _e18; ++i) {
      a(i, ll) = (emu(i) / deltau);
      c(i, ll) = (-a(i, ll));
      h(i, ll) = (fz(ll) * ((((((pomega(1, ll) * pm(i, 1)) * pm0(1)) + ((pomega(3, ll) * pm(i, 3)) * pm0(3))) + ((pomega(5, ll) * pm(i, 5)) * pm0(5))) + ((pomega(7, ll) * pm(i, 7)) * pm0(7)))));
    } }
    { const int _e19 = m_;
    for (i = 1; i <= _e19; ++i) {
      { const int _e20 = i;
      for (j = 1; j <= _e20; ++j) {
        sum0 = (((((pomega(1, ll) * pm(i, 1)) * pm(j, 1)) + ((pomega(3, ll) * pm(i, 3)) * pm(j, 3))) + ((pomega(5, ll) * pm(i, 5)) * pm(j, 5))) + ((pomega(7, ll) * pm(i, 7)) * pm(j, 7)));
        b(i, j, ll) = (-(sum0 * wt(j)));
        b(j, i, ll) = (-(sum0 * wt(i)));
      } }
    } }
    { const int _e21 = m_;
    for (i = 1; i <= _e21; ++i) {
      b(i, i, ll) = (b(i, i, ll) + 1.0e0);
    } }
  } }
  l1 = nd;
  l2 = (nd - 1);
  { const int _e22 = m_;
  for (i = 1; i <= _e22; ++i) {
    sum0 = (((((pomega(1, l1) * pm(i, 1)) * pm0(1)) + ((pomega(3, l1) * pm(i, 3)) * pm0(3))) + ((pomega(5, l1) * pm(i, 5)) * pm0(5))) + ((pomega(7, l1) * pm(i, 7)) * pm0(7)));
    sum2 = (((((pomega(1, l2) * pm(i, 1)) * pm0(1)) + ((pomega(3, l2) * pm(i, 3)) * pm0(3))) + ((pomega(5, l2) * pm(i, 5)) * pm0(5))) + ((pomega(7, l2) * pm(i, 7)) * pm0(7)));
    sum1 = (((((pomega(2, l1) * pm(i, 2)) * pm0(2)) + ((pomega(4, l1) * pm(i, 4)) * pm0(4))) + ((pomega(6, l1) * pm(i, 6)) * pm0(6))) + ((pomega(8, l1) * pm(i, 8)) * pm0(8)));
    sum3 = (((((pomega(2, l2) * pm(i, 2)) * pm0(2)) + ((pomega(4, l2) * pm(i, 4)) * pm0(4))) + ((pomega(6, l2) * pm(i, 6)) * pm0(6))) + ((pomega(8, l2) * pm(i, 8)) * pm0(8)));
    h(i, l1) = (0.5e0 * (((sum0 * fz(l1)) + (sum2 * fz(l2)))));
    a(i, l1) = (0.5e0 * (((sum1 * fz(l1)) + (sum3 * fz(l2)))));
  } }
  { const int _e23 = m_;
  for (i = 1; i <= _e23; ++i) {
    { const int _e24 = i;
    for (j = 1; j <= _e24; ++j) {
      sum0 = (((((pomega(1, l1) * pm(i, 1)) * pm(j, 1)) + ((pomega(3, l1) * pm(i, 3)) * pm(j, 3))) + ((pomega(5, l1) * pm(i, 5)) * pm(j, 5))) + ((pomega(7, l1) * pm(i, 7)) * pm(j, 7)));
      sum2 = (((((pomega(1, l2) * pm(i, 1)) * pm(j, 1)) + ((pomega(3, l2) * pm(i, 3)) * pm(j, 3))) + ((pomega(5, l2) * pm(i, 5)) * pm(j, 5))) + ((pomega(7, l2) * pm(i, 7)) * pm(j, 7)));
      sum1 = (((((pomega(2, l1) * pm(i, 2)) * pm(j, 2)) + ((pomega(4, l1) * pm(i, 4)) * pm(j, 4))) + ((pomega(6, l1) * pm(i, 6)) * pm(j, 6))) + ((pomega(8, l1) * pm(i, 8)) * pm(j, 8)));
      sum3 = (((((pomega(2, l2) * pm(i, 2)) * pm(j, 2)) + ((pomega(4, l2) * pm(i, 4)) * pm(j, 4))) + ((pomega(6, l2) * pm(i, 6)) * pm(j, 6))) + ((pomega(8, l2) * pm(i, 8)) * pm(j, 8)));
      s(i, j) = (-(sum2 * wt(j)));
      s(j, i) = (-(sum2 * wt(i)));
      t(i, j) = (-(sum1 * wt(j)));
      t(j, i) = (-(sum1 * wt(i)));
      v(i, j) = (-(sum3 * wt(j)));
      v(j, i) = (-(sum3 * wt(i)));
      b(i, j, l1) = (-((0.5e0 * ((sum0 + sum2))) * wt(j)));
      b(j, i, l1) = (-((0.5e0 * ((sum0 + sum2))) * wt(i)));
    } }
  } }
  { const int _e25 = m_;
  for (i = 1; i <= _e25; ++i) {
    s(i, i) = (s(i, i) + 1.0e0);
    t(i, i) = (t(i, i) + 1.0e0);
    v(i, i) = (v(i, i) + 1.0e0);
    b(i, i, l1) = (b(i, i, l1) + 1.0e0);
    c(i, l1) = (((((s(i, 1) * a(1, l1)) / emu(1)) + ((s(i, 2) * a(2, l1)) / emu(2))) + ((s(i, 3) * a(3, l1)) / emu(3))) + ((s(i, 4) * a(4, l1)) / emu(4)));
  } }
  { const int _e26 = m_;
  for (i = 1; i <= _e26; ++i) {
    { const int _e27 = m_;
    for (j = 1; j <= _e27; ++j) {
      w(j, i) = (((((s(j, 1) * t(1, i)) / emu(1)) + ((s(j, 2) * t(2, i)) / emu(2))) + ((s(j, 3) * t(3, i)) / emu(3))) + ((s(j, 4) * t(4, i)) / emu(4)));
      u(j, i) = (((((s(j, 1) * v(1, i)) / emu(1)) + ((s(j, 2) * v(2, i)) / emu(2))) + ((s(j, 3) * v(3, i)) / emu(3))) + ((s(j, 4) * v(4, i)) / emu(4)));
    } }
  } }
  deltau = (ztau(l1) - ztau(l2));
  d2 = (0.25e0 * deltau);
  surfac = ((4.0e0 * rfl) / ((1.0e0 + rfl)));
  { const int _e28 = m_;
  for (i = 1; i <= _e28; ++i) {
    d1 = (emu(i) / deltau);
    sum0 = (d1 + (d2 * ((((w(i, 1) + w(i, 2)) + w(i, 3)) + w(i, 4)))));
    sum1 = (surfac * sum0);
    { const int _e29 = m_;
    for (j = 1; j <= _e29; ++j) {
      aa(i, j, l1) = (-(d2 * u(i, j)));
      b(i, j, l1) = ((b(i, j, l1) + (d2 * w(i, j))) - ((sum1 * emu(j)) * wt(j)));
    } }
    h(i, l1) = ((h(i, l1) - ((2.0e0 * d2) * c(i, l1))) + (sum0 * zflux));
  } }
  { const int _e30 = m_;
  for (i = 1; i <= _e30; ++i) {
    d1 = (emu(i) / deltau);
    aa(i, i, l1) = (aa(i, i, l1) + d1);
    b(i, i, l1) = (b(i, i, l1) + d1);
    c(i, l1) = 0.0e0;
  } }
  return;
}

// matinw (fastjx_miesct.f90 lines 716-795)
void matinw(double* b_p, double* a_p) {
  using fastjx_data::w_;
  V3<double> b{b_p, 1, (4), 1, (4), 1, (w_)};
  V3<double> a{a_p, 1, (4), 1, (4), 1, (w_)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MATINW";
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i3 = 1; _i3 <= w_; ++_i3)
    for (int _i2 = 1; _i2 <= 4; ++_i2)
      for (int _i1 = 1; _i1 <= 4; ++_i1)
        a(_i1, _i2, _i3) = b(_i1, _i2, _i3);
  { const int _e4 = w_;
  for (k = 1; k <= _e4; ++k) {
    a(1, 1, k) = (1.0e0 / a(1, 1, k));
    a(2, 1, k) = (a(2, 1, k) * a(1, 1, k));
    a(2, 2, k) = (a(2, 2, k) - (a(2, 1, k) * a(1, 2, k)));
    a(2, 2, k) = (1.0e0 / a(2, 2, k));
    a(2, 3, k) = (a(2, 3, k) - (a(2, 1, k) * a(1, 3, k)));
    a(2, 4, k) = (a(2, 4, k) - (a(2, 1, k) * a(1, 4, k)));
    a(3, 1, k) = (a(3, 1, k) * a(1, 1, k));
    a(3, 2, k) = (((a(3, 2, k) - (a(3, 1, k) * a(1, 2, k)))) * a(2, 2, k));
    a(3, 3, k) = ((a(3, 3, k) - (a(3, 1, k) * a(1, 3, k))) - (a(3, 2, k) * a(2, 3, k)));
    a(3, 3, k) = (1.0e0 / a(3, 3, k));
    a(3, 4, k) = ((a(3, 4, k) - (a(3, 1, k) * a(1, 4, k))) - (a(3, 2, k) * a(2, 4, k)));
    a(4, 1, k) = (a(4, 1, k) * a(1, 1, k));
    a(4, 2, k) = (((a(4, 2, k) - (a(4, 1, k) * a(1, 2, k)))) * a(2, 2, k));
    a(4, 3, k) = ((((a(4, 3, k) - (a(4, 1, k) * a(1, 3, k))) - (a(4, 2, k) * a(2, 3, k)))) * a(3, 3, k));
    a(4, 4, k) = (((a(4, 4, k) - (a(4, 1, k) * a(1, 4, k))) - (a(4, 2, k) * a(2, 4, k))) - (a(4, 3, k) * a(3, 4, k)));
    a(4, 3, k) = (-a(4, 3, k));
    a(4, 2, k) = ((-a(4, 2, k)) - (a(4, 3, k) * a(3, 2, k)));
    a(4, 1, k) = (((-a(4, 1, k)) - (a(4, 2, k) * a(2, 1, k))) - (a(4, 3, k) * a(3, 1, k)));
    a(3, 2, k) = (-a(3, 2, k));
    a(3, 1, k) = ((-a(3, 1, k)) - (a(3, 2, k) * a(2, 1, k)));
    a(2, 1, k) = (-a(2, 1, k));
    a(4, 4, k) = (1.0e0 / a(4, 4, k));
    a(3, 4, k) = (-((a(3, 4, k) * a(4, 4, k)) * a(3, 3, k)));
    a(2, 4, k) = (-((((a(2, 3, k) * a(3, 4, k)) + (a(2, 4, k) * a(4, 4, k)))) * a(2, 2, k)));
    a(2, 3, k) = (-((a(2, 3, k) * a(3, 3, k)) * a(2, 2, k)));
    a(1, 4, k) = (-(((((a(1, 2, k) * a(2, 4, k)) + (a(1, 3, k) * a(3, 4, k))) + (a(1, 4, k) * a(4, 4, k)))) * a(1, 1, k)));
    a(1, 3, k) = (-((((a(1, 2, k) * a(2, 3, k)) + (a(1, 3, k) * a(3, 3, k)))) * a(1, 1, k)));
    a(1, 2, k) = (-((a(1, 2, k) * a(2, 2, k)) * a(1, 1, k)));
    a(1, 1, k) = (((a(1, 1, k) + (a(1, 2, k) * a(2, 1, k))) + (a(1, 3, k) * a(3, 1, k))) + (a(1, 4, k) * a(4, 1, k)));
    a(1, 2, k) = ((a(1, 2, k) + (a(1, 3, k) * a(3, 2, k))) + (a(1, 4, k) * a(4, 2, k)));
    a(1, 3, k) = (a(1, 3, k) + (a(1, 4, k) * a(4, 3, k)));
    a(2, 1, k) = (((a(2, 2, k) * a(2, 1, k)) + (a(2, 3, k) * a(3, 1, k))) + (a(2, 4, k) * a(4, 1, k)));
    a(2, 2, k) = ((a(2, 2, k) + (a(2, 3, k) * a(3, 2, k))) + (a(2, 4, k) * a(4, 2, k)));
    a(2, 3, k) = (a(2, 3, k) + (a(2, 4, k) * a(4, 3, k)));
    a(3, 1, k) = ((a(3, 3, k) * a(3, 1, k)) + (a(3, 4, k) * a(4, 1, k)));
    a(3, 2, k) = ((a(3, 3, k) * a(3, 2, k)) + (a(3, 4, k) * a(4, 2, k)));
    a(3, 3, k) = (a(3, 3, k) + (a(3, 4, k) * a(4, 3, k)));
    a(4, 1, k) = (a(4, 4, k) * a(4, 1, k));
    a(4, 2, k) = (a(4, 4, k) * a(4, 2, k));
    a(4, 3, k) = (a(4, 4, k) * a(4, 3, k));
  } }
  return;
}

}  // namespace lfric::physics::uk
