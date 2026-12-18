// asad_setsteady (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_setsteady.hpp"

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

namespace lfric::physics::uk {

// asad_setsteady (asad_setsteady.f90 lines 101-267)
void asad_setsteady() {
  using asad_mod::ctype;
  using asad_mod::h_in_ss;
  using asad_mod::jpmsp;
  using asad_mod::jpnr;
  using asad_mod::jpspec;
  using asad_mod::jpss;
  using asad_mod::jpssr;
  using asad_mod::n_in_ss;
  using asad_mod::nspi;
  using asad_mod::nssi;
  using asad_mod::nsspi;
  using asad_mod::nsspt;
  using asad_mod::nssri;
  using asad_mod::nssrt;
  using asad_mod::nssrx;
  using asad_mod::nsst;
  using asad_mod::o1d_in_ss;
  using asad_mod::o3p_in_ss;
  using asad_mod::speci;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using um_parcore::mype;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_SETSTEADY";
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int jp = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int issr = uninit_value<int>();
  [[maybe_unused]] A1<int> indss(1, jpss);
  [[maybe_unused]] A1<int> issx(1, jpssr);
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  nsst = 0;
  for (int _i1 = nssi.lb(1); _i1 <= nssi.ub(1); ++_i1)
    nssi(_i1) = 0;
  for (int _i2 = 1; _i2 <= jpss; ++_i2)
    indss(_i2) = 0;
  for (int _i3 = nssrt.lb(1); _i3 <= nssrt.ub(1); ++_i3)
    nssrt(_i3) = 0;
  for (int _i5 = nssrx.lb(2); _i5 <= nssrx.ub(2); ++_i5)
    for (int _i4 = nssrx.lb(1); _i4 <= nssrx.ub(1); ++_i4)
      nssrx(_i4, _i5) = 0;
  for (int _i6 = nsspt.lb(1); _i6 <= nsspt.ub(1); ++_i6)
    nsspt(_i6) = 0;
  for (int _i8 = nssri.lb(2); _i8 <= nssri.ub(2); ++_i8)
    for (int _i7 = nssri.lb(1); _i7 <= nssri.ub(1); ++_i7)
      nssri(_i7, _i8) = 0;
  for (int _i10 = nsspi.lb(2); _i10 <= nsspi.ub(2); ++_i10)
    for (int _i9 = nsspi.lb(1); _i9 <= nsspi.ub(1); ++_i9)
      nsspi(_i9, _i10) = 0;
  ix = 0;
  { const int _e11 = jpspec;
  for (js = 1; js <= _e11; ++js) {
    if (((fstreq(std::string(speci(js)), std::string("O(1D)     "))) && o1d_in_ss)) {
      indss(1) = js;
      ix = (ix + 1);
    } else if (((fstreq(std::string(speci(js)), std::string("O(3P)     "))) && o3p_in_ss)) {
      indss(2) = js;
      ix = (ix + 1);
    } else if (((fstreq(std::string(speci(js)), std::string("N         "))) && n_in_ss)) {
      indss(3) = js;
      ix = (ix + 1);
    } else if (((fstreq(std::string(speci(js)), std::string("H         "))) && h_in_ss)) {
      indss(4) = js;
      ix = (ix + 1);
    } else if ((fstreq(std::string(ctype(js)), std::string("SS")))) {
      ix = (ix + 1);
      indss(ix) = js;
    }
  } }
  { const int _e12 = jpss;
  for (i = 1; i <= _e12; ++i) {
    if ((indss(i) != 0)) {
      if ((fstreq(std::string(ctype(indss(i))), std::string("SS")))) {
        nsst = (nsst + 1);
        nssi(nsst) = indss(i);
      }
    }
  } }
  if ((nsst == 0)) goto lbl_9999;
  if ((nsst > jpss)) {
    throw std::runtime_error("asad_setsteady: lines 183-188 not ported (not run in the BOMEX reference)");
  }
  { const int _e13 = jpnr;
  for (jr = 1; jr <= _e13; ++jr) {
    { const int _e14 = jpmsp;
    for (jp = 1; jp <= _e14; ++jp) {
      { const int _e15 = nsst;
      for (ix = 1; ix <= _e15; ++ix) {
        if ((nspi(jr, jp) == nssi(ix))) {
          if ((jp <= 2)) {
            nssrt(ix) = (nssrt(ix) + 1);
            nssri(ix, nssrt(ix)) = jr;
            nssrx(ix, nssrt(ix)) = (3 - jp);
          } else {
            nsspt(ix) = (nsspt(ix) + 1);
            nsspi(ix, nsspt(ix)) = jr;
          }
        }
      } }
    } }
  } }
  { const int _e16 = nsst;
  for (ix = 1; ix <= _e16; ++ix) {
    i = std::max<int>(nssrt(ix), nsspt(ix));
    if ((i > jpssr)) {
      throw std::runtime_error("asad_setsteady: lines 213-219 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e17 = nsst;
  for (ix = 1; ix <= _e17; ++ix) {
    issr = 0;
    { const int _e18 = jpssr;
    for (i = 1; i <= _e18; ++i) {
      issx(i) = 0;
    } }
    { const int _e19 = nssrt(ix);
    for (i = 1; i <= _e19; ++i) {
      if ((nspi(nssri(ix, i), nssrx(ix, i)) == nssi(ix))) {
        throw std::runtime_error("asad_setsteady: lines 231-239 not ported (not run in the BOMEX reference)");
      }
    } }
    if ((issr != 0)) {
      throw std::runtime_error("asad_setsteady: lines 244-252 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e20 = nsst;
  for (ix = 1; ix <= _e20; ++ix) {
    if (((mype == 0) && (printstatus >= prstatus_oper))) {
      throw std::runtime_error("asad_setsteady: lines 259-260 not ported (not run in the BOMEX reference)");
    }
  } }
  lbl_9999:;
  return;
}

}  // namespace lfric::physics::uk
