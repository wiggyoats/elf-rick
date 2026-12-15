// asad_inijac (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_inijac.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_inijac (asad_inijac.f90 lines 70-528)
void asad_inijac() {
  using asad_mod::specf;
  using asad_mod::ctype;
  using asad_mod::jppjac;
  using asad_mod::jpmsp;
  using asad_mod::jpna;
  using asad_mod::madvtr;
  using asad_mod::moffam;
  using asad_mod::n_in_ss;
  using asad_mod::njacx1;
  using asad_mod::njacx2;
  using asad_mod::njacx3;
  using asad_mod::njcgrp;
  using asad_mod::njcoss;
  using asad_mod::njcoth;
  using asad_mod::nmpjac;
  using asad_mod::nmsjac;
  using asad_mod::nmzjac;
  using asad_mod::npjac1;
  using asad_mod::nsjac1;
  using asad_mod::nsph;
  using asad_mod::nspho2;
  using asad_mod::nspi;
  using asad_mod::nspn;
  using asad_mod::nspno;
  using asad_mod::nspo1d;
  using asad_mod::nspo3;
  using asad_mod::nspo3p;
  using asad_mod::nspoh;
  using asad_mod::nstst;
  using asad_mod::ntrho2;
  using asad_mod::ntrno;
  using asad_mod::ntro3;
  using asad_mod::ntroh;
  using asad_mod::nzjac1;
  using asad_mod::o3p_in_ss;
  using asad_mod::speci;
  using asad_mod::jpspec;
  using asad_mod::jpcspf;
  using asad_mod::jpnr;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_INIJAC";
  [[maybe_unused]] A1<int> ifam(1, jpmsp);
  [[maybe_unused]] A1<int> itr(1, jpmsp);
  [[maybe_unused]] A2<int> ifneg(1, (2 * jpnr), 1, jpcspf);
  [[maybe_unused]] A2<int> ifpos(1, jppjac, 1, jpcspf);
  [[maybe_unused]] A1<int> ifn(1, jpcspf);
  [[maybe_unused]] A1<int> ifp(1, jpcspf);
  [[maybe_unused]] A1<int> ifz(1, jpcspf);
  [[maybe_unused]] A2<int> ifzer(1, jpnr, 1, jpcspf);
  [[maybe_unused]] A1<int> ifs(1, jpcspf);
  [[maybe_unused]] A2<int> ifsss(1, jpnr, 1, jpcspf);
  [[maybe_unused]] int ir1 = uninit_value<int>();
  [[maybe_unused]] int ir2 = uninit_value<int>();
  [[maybe_unused]] int ip1 = uninit_value<int>();
  [[maybe_unused]] int ip2 = uninit_value<int>();
  [[maybe_unused]] int ip3 = uninit_value<int>();
  [[maybe_unused]] int iss = uninit_value<int>();
  [[maybe_unused]] int njx = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int je = uninit_value<int>();
  [[maybe_unused]] int jg = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int irem = uninit_value<int>();
  [[maybe_unused]] int jpnjcx3 = uninit_value<int>();
  [[maybe_unused]] A1<std::string> itype(1, jpmsp, std::string());
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  jpnjcx3 = (((jpnr / ((3 * 3)))) + (3 * 3));
  for (int _i1 = 1; _i1 <= jpcspf; ++_i1)
    ifn(_i1) = 0;
  for (int _i2 = 1; _i2 <= jpcspf; ++_i2)
    ifp(_i2) = 0;
  for (int _i3 = 1; _i3 <= jpcspf; ++_i3)
    ifz(_i3) = 0;
  for (int _i4 = 1; _i4 <= jpcspf; ++_i4)
    ifs(_i4) = 0;
  for (int _i6 = 1; _i6 <= jpcspf; ++_i6)
    for (int _i5 = 1; _i5 <= jpnr; ++_i5)
      ifzer(_i5, _i6) = 0;
  for (int _i8 = 1; _i8 <= jpcspf; ++_i8)
    for (int _i7 = 1; _i7 <= jpnr; ++_i7)
      ifsss(_i7, _i8) = 0;
  { const int _e9 = jpnr;
  for (jr = 1; jr <= _e9; ++jr) {
    ir1 = nspi(jr, 1);
    ir2 = nspi(jr, 2);
    ip1 = nspi(jr, 3);
    ip2 = nspi(jr, 4);
    ip3 = nspi(jr, 5);
    { const int _e10 = jpmsp;
    for (j = 1; j <= _e10; ++j) {
      ifam(j) = 0;
      itype(j) = "  ";
      itr(j) = 0;
    } }
    if ((ir1 != 0)) {
      ifam(1) = moffam(ir1);
      itype(1) = ctype(ir1);
      itr(1) = madvtr(ir1);
    }
    if ((ir2 != 0)) {
      ifam(2) = moffam(ir2);
      itype(2) = ctype(ir2);
      itr(2) = madvtr(ir2);
    }
    if ((ip1 != 0)) {
      ifam(3) = moffam(ip1);
      itype(3) = ctype(ip1);
      itr(3) = madvtr(ip1);
    }
    if ((ip2 != 0)) {
      ifam(4) = moffam(ip2);
      itype(4) = ctype(ip2);
      itr(4) = madvtr(ip2);
    }
    if ((ip3 != 0)) {
      ifam(5) = moffam(ip3);
      itype(5) = ctype(ip3);
      itr(5) = madvtr(ip3);
    }
    if ((ifam(1) != 0)) {
      throw std::runtime_error("asad_inijac: lines 197-236 not ported (not run in the BOMEX reference)");
    }
    if ((ifam(2) != 0)) {
      throw std::runtime_error("asad_inijac: lines 242-281 not ported (not run in the BOMEX reference)");
    }
    if ((itr(1) != 0)) {
      iss = (-1);
      if (((itr(2) == itr(1)) && (ir2 != 0))) {
        iss = (iss - 1);
      }
      if (((itr(3) == itr(1)) && (ip1 != 0))) {
        iss = (iss + 1);
      }
      if (((itr(4) == itr(1)) && (ip2 != 0))) {
        iss = (iss + 1);
      }
      if (((itr(5) == itr(1)) && (ip3 != 0))) {
        iss = (iss + 1);
      }
      if ((iss < 0)) {
        { const int _e11 = std::abs(iss);
        for (je = 1; je <= _e11; ++je) {
          ifn(itr(1)) = (ifn(itr(1)) + 1);
          if ((ifn(itr(1)) > (2 * jpnr))) {
            throw std::runtime_error("asad_inijac: lines 305-310 not ported (not run in the BOMEX reference)");
          }
          ifneg(ifn(itr(1)), itr(1)) = jr;
        } }
      } else if ((iss > 0)) {
        { const int _e12 = iss;
        for (je = 1; je <= _e12; ++je) {
          ifp(itr(1)) = (ifp(itr(1)) + 1);
          if ((ifp(itr(1)) > jppjac)) {
            throw std::runtime_error("asad_inijac: lines 318-323 not ported (not run in the BOMEX reference)");
          }
          ifpos(ifp(itr(1)), itr(1)) = jr;
        } }
      }
    }
    if ((itr(2) != 0)) {
      iss = (-1);
      if (((itr(2) == itr(1)) && (ir1 != 0))) {
        iss = (iss - 1);
      }
      if (((itr(3) == itr(2)) && (ip1 != 0))) {
        iss = (iss + 1);
      }
      if (((itr(4) == itr(2)) && (ip2 != 0))) {
        iss = (iss + 1);
      }
      if (((itr(5) == itr(2)) && (ip3 != 0))) {
        iss = (iss + 1);
      }
      if ((iss < 0)) {
        { const int _e13 = std::abs(iss);
        for (je = 1; je <= _e13; ++je) {
          ifn(itr(2)) = (ifn(itr(2)) + 1);
          if ((ifn(itr(2)) > (2 * jpnr))) {
            throw std::runtime_error("asad_inijac: lines 349-354 not ported (not run in the BOMEX reference)");
          }
          ifneg(ifn(itr(2)), itr(2)) = jr;
        } }
      } else if ((iss > 0)) {
        throw std::runtime_error("asad_inijac: lines 359-370 not ported (not run in the BOMEX reference)");
      }
    }
    { const int _e14 = jpmsp;
    for (j = 1; j <= _e14; ++j) {
      njcoth(jr, j) = itr(j);
    } }
    { const int _e15 = 2;
    for (j = 1; j <= _e15; ++j) {
      if ((itr(j) != 0)) {
        ifz(itr(j)) = (ifz(itr(j)) + 1);
        ifzer(ifz(itr(j)), itr(j)) = jr;
      }
    } }
    { const int _e16 = jpmsp;
    for (j = 1; j <= _e16; ++j) {
      njcoss(jr, j) = 0;
      if ((fstreq(std::string(itype(j)), std::string(jpna)))) {
        if ((fstreq(std::string(speci(nspi(jr, j))), std::string("O(1D)")))) {
          if ((j <= 2)) {
            ifs(1) = (ifs(1) + 1);
            ifsss(ifs(1), 1) = jr;
          }
          njcoss(jr, j) = 1;
        } else if (((o3p_in_ss) && ((fstreq(std::string(speci(nspi(jr, j))), std::string("O(3P)     ")))))) {
          throw std::runtime_error("asad_inijac: lines 397-401 not ported (not run in the BOMEX reference)");
        } else if (((n_in_ss) && ((fstreq(std::string(speci(nspi(jr, j))), std::string("N         ")))))) {
          throw std::runtime_error("asad_inijac: lines 404-408 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  } }
  { const int _e17 = jpcspf;
  for (jc = 1; jc <= _e17; ++jc) {
    njx = (ifn(jc) / 3);
    if ((njx > jpnjcx3)) {
      throw std::runtime_error("asad_inijac: lines 423-429 not ported (not run in the BOMEX reference)");
    }
    i = 1;
    njcgrp(jc, 3) = njx;
    { const int _e18 = njcgrp(jc, 3);
    for (jg = 1; jg <= _e18; ++jg) {
      njacx3(1, jg, jc) = ifneg(i, jc);
      njacx3(2, jg, jc) = ifneg((i + 1), jc);
      njacx3(3, jg, jc) = ifneg((i + 2), jc);
      i = (i + 3);
    } }
    irem = (ifn(jc) % 3);
    if ((irem == 2)) {
      njcgrp(jc, 2) = 1;
      njacx2(1, jc) = ifneg(i, jc);
      njacx2(2, jc) = ifneg((i + 1), jc);
      i = (i + 2);
    } else if ((irem == 1)) {
      njcgrp(jc, 1) = 1;
      njacx1(jc) = ifneg(i, jc);
    }
  } }
  { const int _e19 = jpcspf;
  for (jc = 1; jc <= _e19; ++jc) {
    nmpjac(jc) = ifp(jc);
    if ((ifp(jc) > jppjac)) {
      throw std::runtime_error("asad_inijac: lines 464-470 not ported (not run in the BOMEX reference)");
    }
    { const int _e20 = ifp(jc);
    for (jr = 1; jr <= _e20; ++jr) {
      npjac1(jr, jc) = ifpos(jr, jc);
    } }
  } }
  { const int _e21 = jpcspf;
  for (jc = 1; jc <= _e21; ++jc) {
    nmzjac(jc) = ifz(jc);
    { const int _e22 = ifz(jc);
    for (jr = 1; jr <= _e22; ++jr) {
      nzjac1(jr, jc) = ifzer(jr, jc);
    } }
  } }
  { const int _e23 = nstst;
  for (jc = 1; jc <= _e23; ++jc) {
    nmsjac(jc) = ifs(jc);
    { const int _e24 = ifs(jc);
    for (jr = 1; jr <= _e24; ++jr) {
      nsjac1(jr, jc) = ifsss(jr, jc);
    } }
  } }
  ntro3 = 0;
  ntroh = 0;
  ntrho2 = 0;
  nspo3 = 0;
  nspo1d = 0;
  nspo3p = 0;
  nspoh = 0;
  nspho2 = 0;
  nspno = 0;
  nspn = 0;
  nsph = 0;
  { const int _e25 = jpcspf;
  for (jtr = 1; jtr <= _e25; ++jtr) {
    if ((fstreq(std::string(specf(jtr)), std::string("O3        ")))) ntro3 = jtr;
    if ((fstreq(std::string(specf(jtr)), std::string("OH        ")))) ntroh = jtr;
    if ((fstreq(std::string(specf(jtr)), std::string("HO2       ")))) ntrho2 = jtr;
    if ((fstreq(std::string(specf(jtr)), std::string("NO        ")))) ntrno = jtr;
  } }
  { const int _e26 = jpspec;
  for (jtr = 1; jtr <= _e26; ++jtr) {
    if ((fstreq(std::string(speci(jtr)), std::string("O3        ")))) nspo3 = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("O(1D)     ")))) nspo1d = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("O(3P)     ")))) nspo3p = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("OH        ")))) nspoh = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("HO2       ")))) nspho2 = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("NO        ")))) nspno = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("N         ")))) nspn = jtr;
    if ((fstreq(std::string(speci(jtr)), std::string("H         ")))) nsph = jtr;
  } }
  return;
}

}  // namespace lfric::physics::uk
