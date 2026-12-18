// asad_ftoy (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_ftoy.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/asad_fyinit.hpp"
#include "physics/ukca/gen/asad_fyself.hpp"
#include "physics/ukca/gen/asad_fyfixr.hpp"
#include "physics/ukca/gen/asad_prls.hpp"

namespace lfric::physics::uk {

// asad_ftoy (asad_ftoy.f90 lines 147-559)
void asad_ftoy(lg ofirst, int& iter, int num_iter, int n_points, int ix, int jy, int nlev) {
  using asad_mod::f;
  using asad_mod::y;
  using asad_mod::prod;
  using asad_mod::slos;
  using asad_mod::ratio;
  using asad_mod::qa;
  using asad_mod::peps;
  using asad_mod::cdt;
  using asad_mod::pmintnd;
  using asad_mod::nstst;
  using asad_mod::jpfm;
  using asad_mod::jpif;
  using asad_mod::jpna;
  using asad_mod::moffam;
  using asad_mod::majors;
  using asad_mod::ilstmin;
  using asad_mod::ilft;
  using asad_mod::nodd;
  using asad_mod::nlmajmin;
  using asad_mod::madvtr;
  using asad_mod::nlstst;
  using asad_mod::ctype;
  using asad_mod::ftol;
  using asad_mod::jpspec;
  using ukca_config_specification_mod::ukca_config;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FTOY";
  [[maybe_unused]] A1<double> fro2(1, n_points);
  [[maybe_unused]] A1<double> fro2_old(1, n_points);
  [[maybe_unused]] double damp_ro2 = uninit_value<double>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jit = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int imaj = uninit_value<int>();
  [[maybe_unused]] int istart = uninit_value<int>();
  [[maybe_unused]] int iend = uninit_value<int>();
  [[maybe_unused]] int iodd = uninit_value<int>();
  [[maybe_unused]] int itr = uninit_value<int>();
  [[maybe_unused]] int icode = uninit_value<int>();
  [[maybe_unused]] int iro2 = uninit_value<int>();
  [[maybe_unused]] static int istmin = uninit_value<int>();
  [[maybe_unused]] static int ift = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A1<int> errcodes(1, nstst);
  [[maybe_unused]] double zthresh = uninit_value<double>();
  [[maybe_unused]] double sl = uninit_value<double>();
  [[maybe_unused]] A2<double> zy(1, n_points, 1, jpspec);
  [[maybe_unused]] A1<double> zb(1, n_points);
  [[maybe_unused]] A1<double> zc(1, n_points);
  [[maybe_unused]] A1<double> zd(1, n_points);
  [[maybe_unused]] lg gconv = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  static lg gonce = true;
  static lg first_pass = true;
  static lg gdepem = false;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ifam = 0;
  imaj = 0;
  sl = 0.0;
  zthresh = (2.0 / cdt);
  for (int _i2 = 1; _i2 <= jpspec; ++_i2)
    for (int _i1 = 1; _i1 <= n_points; ++_i1)
      zy(_i1, _i2) = 0.0;
  for (int _i3 = 1; _i3 <= n_points; ++_i3)
    zb(_i3) = 0.0;
  for (int _i4 = 1; _i4 <= n_points; ++_i4)
    zc(_i4) = 0.0;
  for (int _i5 = 1; _i5 <= n_points; ++_i5)
    zd(_i5) = 0.0;
  for (int _i6 = 1; _i6 <= nstst; ++_i6)
    errcodes(_i6) = 0;
  if (first_pass) {
    if (gonce) {
      gonce = false;
      istmin = 0;
      ift = 0;
      { const int _e7 = jpspec;
      for (j = 1; j <= _e7; ++j) {
        ilstmin(j) = 0;
        ilft(j) = 0;
      } }
      { const int _e8 = nstst;
      for (j = 1; j <= _e8; ++j) {
        js = nlstst(j);
        if ((fstreq(std::string(ctype(js)), std::string(jpfm)))) {
          throw std::runtime_error("asad_ftoy: lines 266-271 not ported (not run in the BOMEX reference)");
        } else if ((fstreq(std::string(ctype(js)), std::string(jpif)))) {
          istmin = (istmin + 1);
          ilstmin(istmin) = js;
          ift = (ift + 1);
          ilft(ift) = js;
        } else if ((fstreq(std::string(ctype(js)), std::string(jpna)))) {
          istmin = (istmin + 1);
          ilstmin(istmin) = js;
        } else {
          errcodes(j) = js;
        }
      } }
    }
    first_pass = false;
  }
  if ([&]() { for (int _i9 = 1; _i9 <= nstst; ++_i9) if ((errcodes(_i9) != 0)) return true; return false; }()) {
    throw std::runtime_error("asad_ftoy: lines 292-296 not ported (not run in the BOMEX reference)");
  }
  asad_fyinit(ofirst, n_points, ix, jy, nlev);
  if (ukca_config.l_ukca_ro2_perm) {
    throw std::runtime_error("asad_ftoy: lines 308-336 not ported (not run in the BOMEX reference)");
  }
  if ((nstst == 0)) {
    return;
  }
  if ((ofirst && (iter < 5))) {
    throw std::runtime_error("asad_ftoy: lines 350-353 not ported (not run in the BOMEX reference)");
  }
  if (ofirst) asad_fyself(n_points);
  if ((iter == 0)) {
    asad_fyfixr(n_points);
    return;
  }
  { const int _e10 = iter;
  for (jit = 1; jit <= _e10; ++jit) {
    if ((jit > 1)) {
      { const int _e11 = nstst;
      for (j = 1; j <= _e11; ++j) {
        js = nlstst(j);
        { const int _e12 = n_points;
        for (jl = 1; jl <= _e12; ++jl) {
          if (((std::abs(y(jl, js)) < peps) && (prod(jl, js) > peps))) y(jl, js) = peps;
        } }
      } }
    }
    asad_prls(n_points, istmin, ptr(ilstmin), gdepem);
    { const int _e13 = nstst;
    for (j = 1; j <= _e13; ++j) {
      js = nlstst(j);
      { const int _e14 = n_points;
      for (jl = 1; jl <= _e14; ++jl) {
        ratio(jl, js) = 0.0;
      } }
    } }
    { const int _e15 = istmin;
    for (j = 1; j <= _e15; ++j) {
      js = ilstmin(j);
      { const int _e16 = n_points;
      for (jl = 1; jl <= _e16; ++jl) {
        if ((y(jl, js) < peps)) {
          sl = 0.0;
        } else {
          sl = (slos(jl, js) / y(jl, js));
        }
        if ((qa(jl, js) > peps)) {
          throw std::runtime_error("asad_ftoy: lines 423-431 not ported (not run in the BOMEX reference)");
        } else if (((qa(jl, js) <= peps) && (sl > peps))) {
          y(jl, js) = (prod(jl, js) / sl);
        } else {
          y(jl, js) = 0.0;
        }
      } }
    } }
    istart = nlmajmin(3);
    iend = nlmajmin(4);
    { const int _e17 = nlmajmin(4);
    for (j = nlmajmin(3); j <= _e17; ++j) {
      js = nlmajmin(j);
      iodd = nodd(js);
      ifam = moffam(js);
      imaj = 0;
      if ((ifam != 0)) imaj = majors(ifam);
      { const int _e18 = n_points;
      for (jl = 1; jl <= _e18; ++jl) {
        throw std::runtime_error("asad_ftoy: lines 452-457 not ported (not run in the BOMEX reference)");
      } }
    } }
    { const int _e19 = ift;
    for (j = 1; j <= _e19; ++j) {
      js = ilft(j);
      iodd = nodd(js);
      ifam = moffam(js);
      itr = madvtr(js);
      imaj = majors(ifam);
      if ((ofirst && (jit == 1))) {
        throw std::runtime_error("asad_ftoy: lines 472-480 not ported (not run in the BOMEX reference)");
      }
      { const int _e20 = n_points;
      for (jl = 1; jl <= _e20; ++jl) {
        throw std::runtime_error("asad_ftoy: lines 484-493 not ported (not run in the BOMEX reference)");
      } }
    } }
    istart = nlmajmin(1);
    iend = nlmajmin(2);
    { const int _e21 = iend;
    for (j = istart; j <= _e21; ++j) {
      js = nlmajmin(j);
      iodd = nodd(js);
      ifam = moffam(js);
      { const int _e22 = n_points;
      for (jl = 1; jl <= _e22; ++jl) {
        ratio(jl, js) = (1.0 / ((iodd + ratio(jl, js))));
        y(jl, js) = (f(jl, ifam) * ratio(jl, js));
      } }
    } }
    istart = nlmajmin(3);
    iend = nlmajmin(4);
    { const int _e23 = iend;
    for (j = istart; j <= _e23; ++j) {
      js = nlmajmin(j);
      ifam = moffam(js);
      imaj = majors(ifam);
      if ((!fstreq(std::string(ctype(js)), std::string(jpif)))) {
        throw std::runtime_error("asad_ftoy: lines 519-521 not ported (not run in the BOMEX reference)");
      } else {
        throw std::runtime_error("asad_ftoy: lines 523-526 not ported (not run in the BOMEX reference)");
      }
    } }
    gconv = true;
    { const int _e24 = nstst;
    for (j = 1; j <= _e24; ++j) {
      js = nlstst(j);
      { const int _e25 = n_points;
      for (jl = 1; jl <= _e25; ++jl) {
        if (((std::abs((y(jl, js) - zy(jl, js))) > (ftol * y(jl, js))) && (y(jl, js) > pmintnd(jl)))) gconv = false;
      } }
      if ((!gconv)) break;
    } }
    if (gconv) {
      return;
    }
    { const int _e26 = nstst;
    for (j = 1; j <= _e26; ++j) {
      js = nlstst(j);
      { const int _e27 = n_points;
      for (jl = 1; jl <= _e27; ++jl) {
        zy(jl, js) = y(jl, js);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
