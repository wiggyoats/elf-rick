// asad_inix (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_inix.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"

namespace lfric::physics::uk {

// asad_inix (asad_inix.f90 lines 58-324)
void asad_inix() {
  using asad_mod::ctype;
  using asad_mod::jpif;
  using asad_mod::jpfm;
  using asad_mod::jpfrpx;
  using asad_mod::jpmsp;
  using asad_mod::jpoo;
  using asad_mod::jpna;
  using asad_mod::jpsp;
  using asad_mod::jpspb;
  using asad_mod::ldepd;
  using asad_mod::ldepw;
  using asad_mod::ndepd;
  using asad_mod::ndepw;
  using asad_mod::nf;
  using asad_mod::nfrpx;
  using asad_mod::ngrp;
  using asad_mod::nlall;
  using asad_mod::nldepd;
  using asad_mod::nldepw;
  using asad_mod::nldepx;
  using asad_mod::nlf;
  using asad_mod::nlstst;
  using asad_mod::nnfrp;
  using asad_mod::nprdx1;
  using asad_mod::nprdx2;
  using asad_mod::nprdx3;
  using asad_mod::nspi;
  using asad_mod::nstst;
  using asad_mod::ntabfp;
  using asad_mod::jpspec;
  using asad_mod::jpnr;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_INIX";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jp = uninit_value<int>();
  [[maybe_unused]] int iprd = uninit_value<int>();
  [[maybe_unused]] int igrp3 = uninit_value<int>();
  [[maybe_unused]] int iloss = uninit_value<int>();
  [[maybe_unused]] int ngmax = uninit_value<int>();
  [[maybe_unused]] int iss = uninit_value<int>();
  [[maybe_unused]] int ispec = uninit_value<int>();
  [[maybe_unused]] int jdry = uninit_value<int>();
  [[maybe_unused]] int jwet = uninit_value<int>();
  [[maybe_unused]] int jpnpx3 = uninit_value<int>();
  [[maybe_unused]] A1<int> igrp(1, 3);
  [[maybe_unused]] A1<int> idepd(1, jpspec);
  [[maybe_unused]] A1<int> idepw(1, jpspec);
  [[maybe_unused]] A2<lg> errcodes(1, jpnr, 1, jpmsp);
  std::string itype;
  std::string cmessage;
  [[maybe_unused]] lg gdry = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg gwet = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  jpnpx3 = (((jpnr / ((3 * 3)))) + (3 * 3));
  nstst = 0;
  nf = 0;
  { const int _e1 = jpspec;
  for (js = 1; js <= _e1; ++js) {
    itype = ctype(js);
    nlall(js) = js;
    if ((((fstreq(std::string(itype), std::string(jpfm))) || (fstreq(std::string(itype), std::string(jpif)))) || (fstreq(std::string(itype), std::string(jpna))))) {
      nstst = (nstst + 1);
      nlstst(nstst) = js;
    }
    if (((((fstreq(std::string(itype), std::string(jpfm))) || (fstreq(std::string(itype), std::string(jpif)))) || (fstreq(std::string(itype), std::string(jpsp)))) || (fstreq(std::string(itype), std::string(jpoo))))) {
      nf = (nf + 1);
      nlf(nf) = js;
    }
  } }
  { const int _e2 = jpspec;
  for (js = 1; js <= _e2; ++js) {
    iprd = 0;
    igrp3 = 0;
    { const int _e3 = jpnr;
    for (jr = 1; jr <= _e3; ++jr) {
      if ((nfrpx(jr) == 0)) {
        { const int _e4 = jpmsp;
        for (jp = 3; jp <= _e4; ++jp) {
          if ((nspi(jr, jp) == js)) {
            iprd = (iprd + 1);
            igrp(iprd) = jr;
            if ((iprd == 3)) {
              iprd = 0;
              igrp3 = (igrp3 + 1);
              { const int _e5 = 3;
              for (j = 1; j <= _e5; ++j) {
                nprdx3(j, igrp3, js) = igrp(j);
              } }
            }
          }
        } }
      }
    } }
    ngrp(js, 3) = igrp3;
    if ((iprd == 2)) {
      ngrp(js, 2) = 1;
      nprdx2(1, js) = igrp(1);
      nprdx2(2, js) = igrp(2);
    } else if ((iprd == 1)) {
      ngrp(js, 1) = 1;
      nprdx1(js) = igrp(1);
    }
    iloss = 0;
    igrp3 = 0;
    { const int _e6 = jpnr;
    for (jr = 1; jr <= _e6; ++jr) {
      { const int _e7 = 2;
      for (jp = 1; jp <= _e7; ++jp) {
        if ((nspi(jr, jp) == js)) {
          iloss = (iloss + 1);
          igrp(iloss) = jr;
          if ((iloss == 3)) {
            iloss = 0;
            igrp3 = (igrp3 + 1);
            { const int _e8 = 3;
            for (j = 1; j <= _e8; ++j) {
              nprdx3(j, igrp3, (jpspec + js)) = igrp(j);
            } }
          }
        }
      } }
    } }
    ngrp((jpspec + js), 3) = igrp3;
    if ((iloss == 2)) {
      ngrp((js + jpspec), 2) = 1;
      nprdx2(1, (jpspec + js)) = igrp(1);
      nprdx2(2, (jpspec + js)) = igrp(2);
    } else if ((iloss == 1)) {
      ngrp((js + jpspec), 1) = 1;
      nprdx1((jpspec + js)) = igrp(1);
    }
  } }
  ngmax = ngrp(1, 3);
  { const int _e9 = jpspec;
  for (js = 2; js <= _e9; ++js) {
    ngmax = std::max<int>(ngmax, ngrp(js, 3));
  } }
  if ((ngmax > jpnpx3)) {
    throw std::runtime_error("asad_inix: lines 210-215 not ported (not run in the BOMEX reference)");
  }
  for (int _i11 = 1; _i11 <= jpmsp; ++_i11)
    for (int _i10 = 1; _i10 <= jpnr; ++_i10)
      errcodes(_i10, _i11) = false;
  nnfrp = 0;
  { const int _e12 = jpnr;
  for (jr = 1; jr <= _e12; ++jr) {
    if ((nfrpx(jr) != 0)) {
      { const int _e13 = jpspb;
      for (jp = 3; jp <= _e13; ++jp) {
        iss = nspi(jr, jp);
        if ((iss != 0)) {
          nnfrp = (nnfrp + 1);
          if ((nnfrp > jpfrpx)) {
            errcodes(jr, jp) = true;
          } else {
            ntabfp(nnfrp, 1) = iss;
            ntabfp(nnfrp, 2) = jr;
            ntabfp(nnfrp, 3) = (nfrpx(jr) + ((jp - 3)));
          }
        }
      } }
    }
  } }
  if ([&]() { for (int _i14 = 1; _i14 <= jpnr; ++_i14) for (int _i15 = 1; _i15 <= jpmsp; ++_i15) if (errcodes(_i14, _i15)) return true; return false; }()) {
    throw std::runtime_error("asad_inix: lines 242-246 not ported (not run in the BOMEX reference)");
  }
  ndepd = 0;
  ndepw = 0;
  { const int _e16 = jpspec;
  for (js = 1; js <= _e16; ++js) {
    if (ldepd(js)) {
      ndepd = (ndepd + 1);
      nldepd(ndepd) = js;
    }
    if (ldepw(js)) {
      ndepw = (ndepw + 1);
      nldepw(ndepw) = js;
    }
  } }
  { const int _e17 = jpspec;
  for (js = 1; js <= _e17; ++js) {
    idepd(js) = nldepd(js);
    idepw(js) = nldepw(js);
  } }
  nldepx(1) = 7;
  nldepx(2) = (nldepx(1) - 1);
  { const int _e18 = jpspec;
  for (ispec = 1; ispec <= _e18; ++ispec) {
    gdry = false;
    gwet = false;
    { const int _e19 = jpspec;
    for (j = 1; j <= _e19; ++j) {
      if ((idepd(j) == ispec)) {
        gdry = true;
        jdry = j;
      }
      if ((idepw(j) == ispec)) {
        gwet = true;
        jwet = j;
      }
    } }
    if ((gdry && gwet)) {
      nldepx(2) = (nldepx(2) + 1);
      nldepx(nldepx(2)) = ispec;
      idepd(jdry) = 0;
      idepw(jwet) = 0;
    }
  } }
  nldepx(3) = (nldepx(2) + 1);
  nldepx(4) = (nldepx(3) - 1);
  { const int _e20 = jpspec;
  for (j = 1; j <= _e20; ++j) {
    if ((idepd(j) != 0)) {
      nldepx(4) = (nldepx(4) + 1);
      nldepx(nldepx(4)) = idepd(j);
    }
  } }
  nldepx(5) = (nldepx(4) + 1);
  nldepx(6) = (nldepx(5) - 1);
  { const int _e21 = jpspec;
  for (j = 1; j <= _e21; ++j) {
    if ((idepw(j) != 0)) {
      nldepx(6) = (nldepx(6) + 1);
      nldepx(nldepx(6)) = idepw(j);
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
