// asad_sparse_vars (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_sparse_vars.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/um_parcore.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// setup_spfuljac (asad_sparse_vars.f90 lines 89-459)
void setup_spfuljac() {
  using asad_mod::frpx;
  using asad_mod::jpcspf;
  using asad_mod::jpfrpx;
  using asad_mod::jpmsp;
  using asad_mod::jpspec;
  using asad_mod::madvtr;
  using asad_mod::modified_map;
  using asad_mod::ndepd;
  using asad_mod::ndepw;
  using asad_mod::nfrpx;
  using asad_mod::njcoth;
  using asad_mod::nltrf;
  using asad_mod::nmsjac;
  using asad_mod::nmzjac;
  using asad_mod::nonzero_map;
  using asad_mod::nonzero_map_unordered;
  using asad_mod::npdfr;
  using asad_mod::nstst;
  using asad_mod::ntrf;
  using asad_mod::nzjac1;
  using asad_mod::reorder;
  using asad_mod::spfjsize_max;
  using asad_mod::maxterms;
  using asad_mod::maxfterms;
  using asad_mod::nposterms;
  using asad_mod::nnegterms;
  using asad_mod::nfracterms;
  using asad_mod::posterms;
  using asad_mod::negterms;
  using asad_mod::fracterms;
  using asad_mod::base_tracer;
  using asad_mod::ffrac;
  using asad_mod::total;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using umprintmgr::prstatus_normal;
  using umprintmgr::ummessage;
  using um_parcore::mype;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SETUP_SPFULJAC";
  [[maybe_unused]] int total1 = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A2<int> errcodes(1, spfjsize_max, 1, 3);
  [[maybe_unused]] int irj = uninit_value<int>();
  [[maybe_unused]] int itrd = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int itrcr = uninit_value<int>();
  [[maybe_unused]] int j3 = uninit_value<int>();
  [[maybe_unused]] int jn = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int i1 = uninit_value<int>();
  [[maybe_unused]] int i2 = uninit_value<int>();
  [[maybe_unused]] int isx = uninit_value<int>();
  [[maybe_unused]] int kr = uninit_value<int>();
  [[maybe_unused]] int ikr = uninit_value<int>();
  [[maybe_unused]] int krj = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int itemp1 = uninit_value<int>();
  [[maybe_unused]] A1<int> activity(1, jpcspf);
  [[maybe_unused]] A2<int> permute;
  [[maybe_unused]] A2<int> map;
  using asad_mod::nsjac1;
  using asad_mod::ntro3;
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!map.allocated())) map = A2<int>(1, jpcspf, 1, jpcspf);
  for (int _i2 = map.lb(2); _i2 <= map.ub(2); ++_i2)
    for (int _i1 = map.lb(1); _i1 <= map.ub(1); ++_i1)
      map(_i1, _i2) = 0;
  { const int _e3 = jpcspf;
  for (i = 1; i <= _e3; ++i) {
    map(i, i) = 1;
  } }
  { const int _e4 = ntrf;
  for (jc = 1; jc <= _e4; ++jc) {
    itrcr = nltrf(jc);
    { const int _e5 = nmzjac(itrcr);
    for (j3 = 1; j3 <= _e5; ++j3) {
      irj = nzjac1(j3, itrcr);
      { const int _e6 = jpmsp;
      for (jn = 1; jn <= _e6; ++jn) {
        ij = njcoth(irj, jn);
        if ((ij != 0)) map(ij, itrcr) = 1;
      } }
      if ((npdfr(irj, 1) != 0)) {
        throw std::runtime_error("setup_spfuljac: lines 198-203 not ported (not run in the BOMEX reference)");
      }
    } }
  } }
  { const int _e7 = nstst;
  for (jc = 1; jc <= _e7; ++jc) {
    { const int _e8 = nmsjac(jc);
    for (j3 = 1; j3 <= _e8; ++j3) {
      irj = nsjac1(j3, jc);
      { const int _e9 = jpmsp;
      for (jn = 1; jn <= _e9; ++jn) {
        ij = njcoth(irj, jn);
        if ((ij != 0)) map(ij, ntro3) = 1;
      } }
    } }
  } }
  if ((((ndepw != 0)) || ((ndepd != 0)))) {
    { const int _e9 = jpspec;
    for (js = 1; js <= _e9; ++js) {
      itrd = madvtr(js);
      if ((itrd != 0)) map(itrd, itrd) = 1;
    } }
  }
  total = [&]() { int _sum12 = 0; for (int _i10 = map.lb(1); _i10 <= map.ub(1); ++_i10) for (int _i11 = map.lb(2); _i11 <= map.ub(2); ++_i11)  _sum12 += (map(_i10, _i11)); return _sum12; }();
  if (((mype == 0) && (printstatus >= prstatus_oper))) {
    throw std::runtime_error("setup_spfuljac: lines 236-238 not ported (not run in the BOMEX reference)");
  }
  isx = 0;
  for (int _i14 = nonzero_map.lb(2); _i14 <= nonzero_map.ub(2); ++_i14)
    for (int _i13 = nonzero_map.lb(1); _i13 <= nonzero_map.ub(1); ++_i13)
      nonzero_map(_i13, _i14) = 0;
  { const int _e15 = jpcspf;
  for (i = 1; i <= _e15; ++i) {
    { const int _e16 = jpcspf;
    for (j = 1; j <= _e16; ++j) {
      if ((map(i, j) == 1)) {
        isx = (isx + 1);
        nonzero_map(i, j) = isx;
      }
    } }
  } }
  for (int _i17 = base_tracer.lb(1); _i17 <= base_tracer.ub(1); ++_i17)
    base_tracer(_i17) = 0;
  { const int _e18 = jpcspf;
  for (i = 1; i <= _e18; ++i) {
    { const int _e19 = jpcspf;
    for (j = 1; j <= _e19; ++j) {
      i1 = nonzero_map(j, i);
      if ((i1 > 0)) base_tracer(i1) = i;
    } }
  } }
  { const int _e20 = jpcspf;
  for (i = 1; i <= _e20; ++i) {
    activity(i) = ([&]() { int _sum22 = 0; for (int _i21 = map.lb(1); _i21 <= map.ub(1); ++_i21)  _sum22 += (map(_i21, i)); return _sum22; }() + [&]() { int _sum24 = 0; for (int _i23 = map.lb(2); _i23 <= map.ub(2); ++_i23)  _sum24 += (map(i, _i23)); return _sum24; }());
    reorder(i) = i;
  } }
  { const int _e25 = (jpcspf - 1);
  for (i = 1; i <= _e25; ++i) {
    { const int _e26 = jpcspf;
    for (j = (i + 1); j <= _e26; ++j) {
      if ((activity(i) > activity(j))) {
        itemp1 = reorder(i);
        reorder(i) = reorder(j);
        reorder(j) = itemp1;
        itemp1 = activity(i);
        activity(i) = activity(j);
        activity(j) = itemp1;
      }
    } }
  } }
  { const int _e27 = jpcspf;
  for (i = 1; i <= _e27; ++i) {
    if (((mype == 0) && (printstatus >= prstatus_oper))) {
      throw std::runtime_error("setup_spfuljac: lines 288-290 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((!permute.allocated())) permute = A2<int>(1, jpcspf, 1, jpcspf);
  for (int _i29 = permute.lb(2); _i29 <= permute.ub(2); ++_i29)
    for (int _i28 = permute.lb(1); _i28 <= permute.ub(1); ++_i28)
      permute(_i28, _i29) = 0;
  { const int _e30 = jpcspf;
  for (i = 1; i <= _e30; ++i) {
    permute(i, reorder(i)) = 1;
  } }
  {  // hand: nonzero_map_unordered = MATMUL(MATMUL(permute, nonzero_map), TRANSPOSE(permute)) (integer, exact)
    const int n_ = jpcspf;
    A2<int> pa_(1, n_, 1, n_);
    for (int j_ = 1; j_ <= n_; ++j_)
      for (int i_ = 1; i_ <= n_; ++i_) {
        int s_ = 0;
        for (int k_ = 1; k_ <= n_; ++k_) s_ += permute(i_, k_) * nonzero_map(k_, j_);
        pa_(i_, j_) = s_;
      }
    A2<int> r_(1, n_, 1, n_);
    for (int j_ = 1; j_ <= n_; ++j_)
      for (int i_ = 1; i_ <= n_; ++i_) {
        int s_ = 0;
        for (int k_ = 1; k_ <= n_; ++k_) s_ += pa_(i_, k_) * permute(j_, k_);
        r_(i_, j_) = s_;
      }
    nonzero_map_unordered = r_;
  }
  if (permute.allocated()) permute = decltype(permute)();
  if (map.allocated()) map = decltype(map)();
  total1 = total;
  for (int _i34 = modified_map.lb(2); _i34 <= modified_map.ub(2); ++_i34)
    for (int _i33 = modified_map.lb(1); _i33 <= modified_map.ub(1); ++_i33)
      modified_map(_i33, _i34) = nonzero_map_unordered((_i33 - (modified_map.lb(1)) + (nonzero_map_unordered.lb(1))), (_i34 - (modified_map.lb(2)) + (nonzero_map_unordered.lb(2))));
  { const int _e35 = jpcspf;
  for (kr = 1; kr <= _e35; ++kr) {
    { const int _e36 = jpcspf;
    for (i = (kr + 1); i <= _e36; ++i) {
      ikr = modified_map(i, kr);
      if ((ikr > 0)) {
        { const int _e37 = jpcspf;
        for (j = (kr + 1); j <= _e37; ++j) {
          krj = modified_map(kr, j);
          if ((krj > 0)) {
            ij = modified_map(i, j);
            if ((ij <= 0)) {
              total1 = (total1 + 1);
              modified_map(i, j) = total1;
            }
          }
        } }
      }
    } }
  } }
  if ((total1 > spfjsize_max)) {
    throw std::runtime_error("setup_spfuljac: lines 341-345 not ported (not run in the BOMEX reference)");
  }
  if (((mype == 0) && (printstatus >= prstatus_normal))) {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("asad_sparse_vars")), nullptr, nullptr, nullptr, nullptr);
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("asad_sparse_vars")), nullptr, nullptr, nullptr, nullptr);
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("asad_sparse_vars")), nullptr, nullptr, nullptr, nullptr);
  }
  for (int _i38 = nposterms.lb(1); _i38 <= nposterms.ub(1); ++_i38)
    nposterms(_i38) = 0;
  for (int _i39 = nnegterms.lb(1); _i39 <= nnegterms.ub(1); ++_i39)
    nnegterms(_i39) = 0;
  for (int _i40 = nfracterms.lb(1); _i40 <= nfracterms.ub(1); ++_i40)
    nfracterms(_i40) = 0;
  for (int _i42 = posterms.lb(2); _i42 <= posterms.ub(2); ++_i42)
    for (int _i41 = posterms.lb(1); _i41 <= posterms.ub(1); ++_i41)
      posterms(_i41, _i42) = 0;
  for (int _i44 = negterms.lb(2); _i44 <= negterms.ub(2); ++_i44)
    for (int _i43 = negterms.lb(1); _i43 <= negterms.ub(1); ++_i43)
      negterms(_i43, _i44) = 0;
  for (int _i46 = fracterms.lb(2); _i46 <= fracterms.ub(2); ++_i46)
    for (int _i45 = fracterms.lb(1); _i45 <= fracterms.ub(1); ++_i45)
      fracterms(_i45, _i46) = 0;
  for (int _i48 = ffrac.lb(2); _i48 <= ffrac.ub(2); ++_i48)
    for (int _i47 = ffrac.lb(1); _i47 <= ffrac.ub(1); ++_i47)
      ffrac(_i47, _i48) = 0.0;
  for (int _i50 = 1; _i50 <= 3; ++_i50)
    for (int _i49 = 1; _i49 <= spfjsize_max; ++_i49)
      errcodes(_i49, _i50) = 0;
  { const int _e51 = ntrf;
  for (jc = 1; jc <= _e51; ++jc) {
    itrcr = nltrf(jc);
    { const int _e52 = nmzjac(itrcr);
    for (j3 = 1; j3 <= _e52; ++j3) {
      irj = nzjac1(j3, itrcr);
      { const int _e53 = jpmsp;
      for (jn = 1; jn <= _e53; ++jn) {
        ij = njcoth(irj, jn);
        if ((ij != 0)) {
          i = nonzero_map(ij, itrcr);
          if ((jn < 3)) {
            nnegterms(i) = (nnegterms(i) + 1);
            if ((nnegterms(i) > maxterms)) {
              errcodes(i, 1) = 1;
            } else if ([&]() { for (int _i54 = 1; _i54 <= 3; ++_i54) if (!((errcodes(i, _i54) == 0))) return false; return true; }()) {
              negterms(i, nnegterms(i)) = irj;
            }
          } else {
            if ((nfrpx(irj) == 0)) {
              nposterms(i) = (nposterms(i) + 1);
              if ((nposterms(i) > maxterms)) {
                errcodes(i, 1) = 2;
              } else if ([&]() { for (int _i55 = 1; _i55 <= 3; ++_i55) if (!((errcodes(i, _i55) == 0))) return false; return true; }()) {
                posterms(i, nposterms(i)) = irj;
              }
            } else {
              nfracterms(i) = (nfracterms(i) + 1);
              if ((nfracterms(i) > maxfterms)) {
                errcodes(i, 1) = 3;
              }
              if ((((nfrpx(irj) + jn) - 3) > jpfrpx)) {
                errcodes(i, 2) = i;
                errcodes(i, 3) = jn;
              } else if ([&]() { for (int _i56 = 1; _i56 <= 3; ++_i56) if (!((errcodes(i, _i56) == 0))) return false; return true; }()) {
                fracterms(i, nfracterms(i)) = irj;
                ffrac(i, nfracterms(i)) = frpx(((nfrpx(irj) + jn) - 3));
              }
            }
          }
        }
      } }
      if ((npdfr(irj, 1) != 0)) {
        throw std::runtime_error("setup_spfuljac: lines 417-429 not ported (not run in the BOMEX reference)");
      }
    } }
  } }
  if ([&]() { for (int _i57 = 1; _i57 <= spfjsize_max; ++_i57) for (int _i58 = 1; _i58 <= 3; ++_i58) if ((errcodes(_i57, _i58) != 0)) return true; return false; }()) {
    throw std::runtime_error("setup_spfuljac: lines 437-454 not ported (not run in the BOMEX reference)");
  }
  return;
}

// spfuljac (asad_sparse_vars.f90 lines 463-603)
void spfuljac(int n_points, double cdt, double min_pivot, int* nonzero_map_p, double* spfj_p) {
  using asad_mod::ctype;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::f;
  using asad_mod::jpcspf;
  using asad_mod::jpspec;
  using asad_mod::madvtr;
  using asad_mod::moffam;
  using asad_mod::ndepd;
  using asad_mod::ndepw;
  using asad_mod::nmsjac;
  using asad_mod::nstst;
  using asad_mod::prk;
  using asad_mod::spfjsize_max;
  using asad_mod::nposterms;
  using asad_mod::nnegterms;
  using asad_mod::nfracterms;
  using asad_mod::posterms;
  using asad_mod::negterms;
  using asad_mod::fracterms;
  using asad_mod::base_tracer;
  using asad_mod::ffrac;
  using asad_mod::y;
  using asad_mod::total;
  V2<int> nonzero_map{nonzero_map_p, 1, (jpcspf), 1, (jpcspf)};
  V2<double> spfj{spfj_p, 1, (n_points), 1, (spfjsize_max)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SPFULJAC";
  [[maybe_unused]] double deltt = uninit_value<double>();
  using asad_mod::deriv;
  using asad_mod::jpmsp;
  using asad_mod::njcoth;
  using asad_mod::nsjac1;
  using asad_mod::ntro3;
  std::string ityped;
  [[maybe_unused]] int p = uninit_value<int>();
  [[maybe_unused]] int irj = uninit_value<int>();
  [[maybe_unused]] int ifamd = uninit_value<int>();
  [[maybe_unused]] int itrd = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int j3 = uninit_value<int>();
  [[maybe_unused]] int jn = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpcspf;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_points;
    for (jl = 1; jl <= _e2; ++jl) {
      if ((f(jl, i) < min_pivot)) {
        f(jl, i) = min_pivot;
      }
    } }
  } }
  deltt = (1.0 / cdt);
  for (int _i4 = 1; _i4 <= spfjsize_max; ++_i4)
    for (int _i3 = 1; _i3 <= n_points; ++_i3)
      spfj(_i3, _i4) = 0.0;
  { const int _e5 = jpcspf;
  for (i = 1; i <= _e5; ++i) {
    for (int _i6 = 1; _i6 <= n_points; ++_i6)
      spfj(_i6, nonzero_map(i, i)) = (-(deltt * f((_i6 - (1) + (f.lb(1))), i)));
  } }
  { const int _e7 = total;
  for (p = 1; p <= _e7; ++p) {
    { const int _e8 = 1; const int _s9 = (-1);
    for (i = nposterms(p); _s9 > 0 ? i <= _e8 : i >= _e8; i += _s9) {
      for (int _i10 = 1; _i10 <= n_points; ++_i10)
        spfj(_i10, p) = (spfj(_i10, p) + prk((_i10 - (1) + (prk.lb(1))), posterms(p, i)));
    } }
    { const int _e11 = 1; const int _s12 = (-1);
    for (i = nnegterms(p); _s12 > 0 ? i <= _e11 : i >= _e11; i += _s12) {
      for (int _i13 = 1; _i13 <= n_points; ++_i13)
        spfj(_i13, p) = (spfj(_i13, p) - prk((_i13 - (1) + (prk.lb(1))), negterms(p, i)));
    } }
    { const int _e14 = 1; const int _s15 = (-1);
    for (i = nfracterms(p); _s15 > 0 ? i <= _e14 : i >= _e14; i += _s15) {
      for (int _i16 = 1; _i16 <= n_points; ++_i16)
        spfj(_i16, p) = (spfj(_i16, p) + (ffrac(p, i) * prk((_i16 - (1) + (prk.lb(1))), fracterms(p, i))));
    } }
  } }
  { const int _e17 = nstst;
  for (jc = 1; jc <= _e17; ++jc) {
    { const int _e18 = nmsjac(jc);
    for (j3 = 1; j3 <= _e18; ++j3) {
      irj = nsjac1(j3, jc);
      { const int _e19 = jpmsp;
      for (jn = 1; jn <= _e19; ++jn) {
        ij = njcoth(irj, jn);
        if ((ij != 0)) {
          p = nonzero_map(ij, ntro3);
          if ((jn < 3)) {
            for (int _i20 = 1; _i20 <= n_points; ++_i20)
              spfj(_i20, p) = (spfj(_i20, p) - (prk((_i20 - (1) + (prk.lb(1))), irj) * deriv((_i20 - (1) + (deriv.lb(1))), jc, 1)));
          } else {
            for (int _i21 = 1; _i21 <= n_points; ++_i21)
              spfj(_i21, p) = (spfj(_i21, p) + (prk((_i21 - (1) + (prk.lb(1))), irj) * deriv((_i21 - (1) + (deriv.lb(1))), jc, 1)));
          }
        }
      } }
    } }
  } }
  if ((((ndepw != 0)) || ((ndepd != 0)))) {
    { const int _e19 = jpspec;
    for (js = 1; js <= _e19; ++js) {
      ifamd = moffam(js);
      itrd = madvtr(js);
      ityped = ctype(js);
      if ((ifamd != 0)) {
        throw std::runtime_error("spfuljac: lines 578-583 not ported (not run in the BOMEX reference)");
      }
      if ((itrd != 0)) {
        p = nonzero_map(itrd, itrd);
        for (int _i20 = 1; _i20 <= n_points; ++_i20)
          spfj(_i20, p) = (spfj(_i20, p) - (((dpd((_i20 - (1) + (dpd.lb(1))), js) + dpw((_i20 - (1) + (dpw.lb(1))), js))) * y((_i20 - (1) + (y.lb(1))), js)));
      }
    } }
  }
  { const int _e21 = total;
  for (p = 1; p <= _e21; ++p) {
    for (int _i22 = 1; _i22 <= n_points; ++_i22)
      spfj(_i22, p) = (spfj(_i22, p) / f((_i22 - (1) + (f.lb(1))), base_tracer(p)));
  } }
  return;
}

// splinslv2 (asad_sparse_vars.f90 lines 607-728)
void splinslv2(int n_points, double* bb_p, double* xx_p, double min_pivot, double max_val, int* nonzero_map_unordered_p, int* modified_map_p, double* spfj_p) {
  using asad_mod::jpcspf;
  using asad_mod::spfjsize_max;
  using asad_mod::total;
  V2<double> bb{bb_p, 1, (n_points), 1, (jpcspf)};
  V2<double> xx{xx_p, 1, (n_points), 1, (jpcspf)};
  V2<int> nonzero_map_unordered{nonzero_map_unordered_p, 1, (jpcspf), 1, (jpcspf)};
  V2<int> modified_map{modified_map_p, 1, (jpcspf), 1, (jpcspf)};
  V2<double> spfj{spfj_p, 1, (n_points) - (1) + 1, 1, (spfjsize_max) - (1) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SPLINSLV2";
  [[maybe_unused]] int total1 = uninit_value<int>();
  [[maybe_unused]] int kr = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ikr = uninit_value<int>();
  [[maybe_unused]] int krj = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] A2<double> bb1(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> xx1(1, n_points, 1, jpcspf);
  [[maybe_unused]] A1<double> pivot(1, n_points);
  [[maybe_unused]] A1<double> kfact(1, n_points);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = total;
  for (j = 1; j <= _e1; ++j) {
    { const int _e2 = n_points;
    for (jl = 1; jl <= _e2; ++jl) {
      spfj(jl, j) = fmin2(fmax2(spfj(jl, j), (-max_val)), max_val);
    } }
  } }
  total1 = total;
  for (int _i4 = 1; _i4 <= jpcspf; ++_i4)
    for (int _i3 = 1; _i3 <= jpcspf; ++_i3)
      modified_map(_i3, _i4) = nonzero_map_unordered(_i3, _i4);
  { const int _e5 = jpcspf;
  for (kr = 1; kr <= _e5; ++kr) {
    for (int _i6 = 1; _i6 <= n_points; ++_i6)
      pivot(_i6) = spfj(_i6, modified_map(kr, kr));
    for (int _i7 = 1; _i7 <= n_points; ++_i7) {
      const bool _m8 = (std::abs(pivot(_i7)) > min_pivot);
      if (_m8) pivot(_i7) = (1.0 / pivot(_i7));
      else pivot(_i7) = max_val;
    }
    { const int _e9 = jpcspf;
    for (i = (kr + 1); i <= _e9; ++i) {
      ikr = modified_map(i, kr);
      if ((ikr > 0)) {
        for (int _i10 = 1; _i10 <= n_points; ++_i10)
          kfact(_i10) = (spfj(_i10, ikr) * pivot(_i10));
        for (int _i11 = 1; _i11 <= n_points; ++_i11)
          spfj(_i11, ikr) = kfact(_i11);
        { const int _e12 = jpcspf;
        for (j = (kr + 1); j <= _e12; ++j) {
          krj = modified_map(kr, j);
          if ((krj > 0)) {
            ij = modified_map(i, j);
            if ((ij > 0)) {
              for (int _i13 = 1; _i13 <= n_points; ++_i13)
                spfj(_i13, ij) = (spfj(_i13, ij) - (kfact(_i13) * spfj(_i13, krj)));
            } else {
              total1 = (total1 + 1);
              modified_map(i, j) = total1;
              for (int _i14 = 1; _i14 <= n_points; ++_i14)
                spfj(_i14, total1) = (-(kfact(_i14) * spfj(_i14, krj)));
            }
          }
        } }
      }
    } }
  } }
  { const int _e15 = total1;
  for (j = 1; j <= _e15; ++j) {
    { const int _e16 = n_points;
    for (jl = 1; jl <= _e16; ++jl) {
      spfj(jl, j) = fmin2(fmax2(spfj(jl, j), (-max_val)), max_val);
    } }
  } }
  spresolv2(n_points, ptr(bb), ptr(xx), min_pivot, ptr(modified_map), ptr(spfj), max_val);
  return;
}

// spresolv2 (asad_sparse_vars.f90 lines 732-816)
void spresolv2(int n_points, double* bb_p, double* xx_p, double min_pivot, int* modified_map_p, double* spfj_p, double max_val) {
  using asad_mod::jpcspf;
  using asad_mod::reorder;
  using asad_mod::spfjsize_max;
  V2<double> bb{bb_p, 1, (n_points), 1, (jpcspf)};
  V2<double> xx{xx_p, 1, (n_points), 1, (jpcspf)};
  V2<int> modified_map{modified_map_p, 1, (jpcspf), 1, (jpcspf)};
  V2<double> spfj{spfj_p, 1, (n_points), 1, (spfjsize_max)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SPRESOLV2";
  [[maybe_unused]] int kr = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int krj = uninit_value<int>();
  [[maybe_unused]] int ikr = uninit_value<int>();
  [[maybe_unused]] A2<double> bb1(1, n_points, 1, jpcspf);
  [[maybe_unused]] A2<double> xx1(1, n_points, 1, jpcspf);
  [[maybe_unused]] A1<double> pivot(1, n_points);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpcspf;
  for (i = 1; i <= _e1; ++i) {
    for (int _i2 = 1; _i2 <= n_points; ++_i2)
      bb1(_i2, i) = bb(_i2, reorder(i));
  } }
  { const int _e3 = (jpcspf - 1);
  for (kr = 1; kr <= _e3; ++kr) {
    { const int _e4 = jpcspf;
    for (i = (kr + 1); i <= _e4; ++i) {
      ikr = modified_map(i, kr);
      if ((ikr > 0)) {
        for (int _i5 = 1; _i5 <= n_points; ++_i5)
          bb1(_i5, i) = (bb1(_i5, i) - (spfj(_i5, ikr) * bb1(_i5, kr)));
      }
    } }
  } }
  { const int _e6 = 1; const int _s7 = (-1);
  for (kr = jpcspf; _s7 > 0 ? kr <= _e6 : kr >= _e6; kr += _s7) {
    for (int _i8 = 1; _i8 <= n_points; ++_i8)
      xx1(_i8, kr) = bb1(_i8, kr);
    { const int _e9 = jpcspf;
    for (j = (kr + 1); j <= _e9; ++j) {
      krj = modified_map(kr, j);
      if ((krj > 0)) {
        for (int _i10 = 1; _i10 <= n_points; ++_i10)
          xx1(_i10, kr) = (xx1(_i10, kr) - (spfj(_i10, krj) * xx1(_i10, j)));
      }
    } }
    for (int _i11 = 1; _i11 <= n_points; ++_i11)
      pivot(_i11) = spfj(_i11, modified_map(kr, kr));
    for (int _i12 = 1; _i12 <= n_points; ++_i12) {
      const bool _m13 = (std::abs(pivot(_i12)) < min_pivot);
      if (_m13) pivot(_i12) = min_pivot;
    }
    if ((max_val > 0)) {
      for (int _i14 = 1; _i14 <= n_points; ++_i14)
        xx1(_i14, kr) = (fmin2(fmax2(xx1(_i14, kr), (-max_val)), max_val) / pivot(_i14));
    } else {
      for (int _i15 = 1; _i15 <= n_points; ++_i15)
        xx1(_i15, kr) = (xx1(_i15, kr) / pivot(_i15));
    }
  } }
  for (int _i17 = 1; _i17 <= jpcspf; ++_i17)
    for (int _i16 = 1; _i16 <= n_points; ++_i16)
      xx(_i16, _i17) = 0.0;
  { const int _e18 = jpcspf;
  for (i = 1; i <= _e18; ++i) {
    for (int _i19 = 1; _i19 <= n_points; ++_i19)
      xx(_i19, reorder(i)) = xx1(_i19, i);
  } }
  return;
}

}  // namespace lfric::physics::uk
