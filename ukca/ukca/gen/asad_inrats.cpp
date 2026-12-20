// asad_inrats (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_inrats.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_inrats_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/modules/um_parcore.hpp"

namespace lfric::physics::uk {

// asad_inrats_set_sp_lists (asad_inrats.f90 lines 82-320)
void asad_inrats_set_sp_lists() {
  using asad_mod::o1d_in_ss;
  using asad_mod::o3p_in_ss;
  using asad_mod::n_in_ss;
  using asad_mod::h_in_ss;
  using asad_mod::advt;
  using asad_mod::specf;
  using asad_mod::ctype;
  using asad_mod::family;
  using asad_mod::jpfm;
  using asad_mod::jpif;
  using asad_mod::jpna;
  using asad_mod::jpoo;
  using asad_mod::jpsp;
  using asad_mod::nadvt;
  using asad_mod::nltr3;
  using asad_mod::nltrf;
  using asad_mod::nnaf;
  using asad_mod::nodd;
  using asad_mod::ntr3;
  using asad_mod::ntrf;
  using asad_mod::nro2;
  using asad_mod::speci;
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using ukca_chem_defs_mod::chch_defs;
  using ukca_config_specification_mod::ukca_config;
  using asad_inrats_mod::iadv;
  using asad_inrats_mod::ispf;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_INRATS_SET_SP_LISTS";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A2<int> errcodes(1, jpspec, 1, 3);
  [[maybe_unused]] int inadv = uninit_value<int>();
  [[maybe_unused]] int iro2 = uninit_value<int>();
  [[maybe_unused]] int jadv = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] lg l_fa = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  o1d_in_ss = false;
  o3p_in_ss = false;
  n_in_ss = false;
  h_in_ss = false;
  { const int _e1 = jpspec;
  for (k = 1; k <= _e1; ++k) {
    if (((fstreq(std::string(chch_defs(k).speci), std::string("O(1D)     "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) o1d_in_ss = true;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("O(3P)     "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) o3p_in_ss = true;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("N         "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) n_in_ss = true;
    if (((fstreq(std::string(chch_defs(k).speci), std::string("H         "))) && (fstreq(std::string(fsubstr(chch_defs(k).ctype, 1, 2)), std::string(jpna))))) h_in_ss = true;
  } }
  if (((!o1d_in_ss) && ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)))) {
    throw std::runtime_error("asad_inrats_set_sp_lists: lines 150-152 not ported (not run in the BOMEX reference)");
  }
  for (int _i2 = nltrf.lb(1); _i2 <= nltrf.ub(1); ++_i2)
    nltrf(_i2) = 0;
  for (int _i3 = nltr3.lb(1); _i3 <= nltr3.ub(1); ++_i3)
    nltr3(_i3) = 0;
  if ((chch_defs.size() != jpspec)) {
    throw std::runtime_error("asad_inrats_set_sp_lists: lines 161-166 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = jpspec;
  for (k = 1; k <= _e4; ++k) {
    speci(k) = chch_defs(k).speci;
    nodd(k) = chch_defs(k).nodd;
    ctype(k) = fsubstr(chch_defs(k).ctype, 1, 2);
    family(k) = chch_defs(k).family;
  } }
  iadv = 0;
  inadv = 0;
  ntrf = 0;
  nnaf = 0;
  ntr3 = 0;
  iro2 = 0;
  nro2 = 0;
  ispf = 0;
  for (int _i6 = 1; _i6 <= 3; ++_i6)
    for (int _i5 = 1; _i5 <= jpspec; ++_i5)
      errcodes(_i5, _i6) = 0;
  { const int _e7 = jpspec;
  for (js = 1; js <= _e7; ++js) {
    if (((!fstreq(std::string(ctype(js)), std::string(jpfm))) && (!fstreq(std::string(ctype(js)), std::string(jpif))))) family(js) = "          ";
    if ((fstreq(std::string(ctype(js)), std::string(jpsp)))) {
      iadv = (iadv + 1);
      ntrf = (ntrf + 1);
      ispf = (ispf + 1);
      if ((iadv > jpctr)) {
        errcodes(js, 1) = iadv;
      } else {
        advt(iadv) = speci(js);
      }
      nltrf(ntrf) = ispf;
      specf(ntrf) = speci(js);
    } else if ((fstreq(std::string(ctype(js)), std::string(jpoo)))) {
      throw std::runtime_error("asad_inrats_set_sp_lists: lines 207-244 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(ctype(js)), std::string(jpna)))) {
      inadv = (inadv + 1);
      nnaf = (nnaf + 1);
      nadvt(inadv) = speci(js);
    } else if (((fstreq(std::string(ctype(js)), std::string(jpfm))) || (fstreq(std::string(ctype(js)), std::string(jpif))))) {
      throw std::runtime_error("asad_inrats_set_sp_lists: lines 252-280 not ported (not run in the BOMEX reference)");
    }
  } }
  if ([&]() { for (int _i8 = 1; _i8 <= jpspec; ++_i8) for (int _i9 = 1; _i9 <= 3; ++_i9) if ((errcodes(_i8, _i9) != 0)) return true; return false; }()) {
    throw std::runtime_error("asad_inrats_set_sp_lists: lines 286-314 not ported (not run in the BOMEX reference)");
  }
  return;
}

// asad_inrats (asad_inrats.f90 lines 323-883)
void asad_inrats() {
  using asad_mod::ab;
  using asad_mod::specf;
  using asad_mod::at;
  using asad_mod::ctype;
  using asad_mod::family;
  using asad_mod::frpb;
  using asad_mod::frph;
  using asad_mod::frpj;
  using asad_mod::frpt;
  using asad_mod::frpx;
  using asad_mod::jpfrpb;
  using asad_mod::jpfrph;
  using asad_mod::jpfrpj;
  using asad_mod::jpfrpt;
  using asad_mod::jpif;
  using asad_mod::jpspb;
  using asad_mod::jpsph;
  using asad_mod::jpspj;
  using asad_mod::jpspt;
  using asad_mod::madvtr;
  using asad_mod::majors;
  using asad_mod::moffam;
  using asad_mod::nbrkx;
  using asad_mod::nfrpx;
  using asad_mod::nhrkx;
  using asad_mod::nlmajmin;
  using asad_mod::nuni;
  using asad_mod::nprkx;
  using asad_mod::nspi;
  using asad_mod::ntrf;
  using asad_mod::ntrkx;
  using asad_mod::spb;
  using asad_mod::speci;
  using asad_mod::sph;
  using asad_mod::spj;
  using asad_mod::spt;
  using asad_mod::jpctr;
  using asad_mod::jpspec;
  using asad_mod::jpcspf;
  using asad_mod::jpbk;
  using asad_mod::jptk;
  using asad_mod::jppj;
  using asad_mod::jphk;
  using asad_mod::jpnr;
  using ukca_chem_defs_mod::ratb_defs;
  using ukca_chem_defs_mod::ratt_defs;
  using ukca_chem_defs_mod::ratj_defs;
  using ukca_chem_defs_mod::rath_defs;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using um_parcore::mype;
  using asad_inrats_mod::iadv;
  using asad_inrats_mod::ispf;
  const std::string nullx = "          ";
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_INRATS";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A2<int> ispb(1, (jpbk + 1), 1, jpspb);
  [[maybe_unused]] A2<int> ispt(1, (jptk + 1), 1, jpspt);
  [[maybe_unused]] A2<int> ispj(1, (jppj + 1), 1, jpspj);
  [[maybe_unused]] A2<int> isph(1, (jphk + 1), 1, jpsph);
  [[maybe_unused]] A1<int> ifrpbx(1, (jpbk + 1));
  [[maybe_unused]] A1<int> ifrpjx(1, (jppj + 1));
  [[maybe_unused]] A1<int> ifrptx(1, (jptk + 1));
  [[maybe_unused]] A1<int> ifrphx(1, (jphk + 1));
  [[maybe_unused]] A1<int> ilmin(1, jpspec);
  [[maybe_unused]] A1<int> ilmaj(1, jpspec);
  [[maybe_unused]] int imajor = uninit_value<int>();
  [[maybe_unused]] int iminor = uninit_value<int>();
  [[maybe_unused]] int ix = uninit_value<int>();
  [[maybe_unused]] int icount = uninit_value<int>();
  [[maybe_unused]] int ifam = uninit_value<int>();
  [[maybe_unused]] int imaj = uninit_value<int>();
  [[maybe_unused]] int iflag = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jf = uninit_value<int>();
  [[maybe_unused]] int jb = uninit_value<int>();
  [[maybe_unused]] int jctr = uninit_value<int>();
  [[maybe_unused]] int jcspf = uninit_value<int>();
  [[maybe_unused]] int jh = uninit_value<int>();
  [[maybe_unused]] int jj = uninit_value<int>();
  [[maybe_unused]] int jp = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jspb = uninit_value<int>();
  [[maybe_unused]] int jsph = uninit_value<int>();
  [[maybe_unused]] int jspj = uninit_value<int>();
  [[maybe_unused]] int jspt = uninit_value<int>();
  [[maybe_unused]] int jt = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ind = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i2 = 1; _i2 <= jpspb; ++_i2)
    for (int _i1 = 1; _i1 <= (jpbk + 1); ++_i1)
      ispb(_i1, _i2) = 0;
  for (int _i3 = 1; _i3 <= (jpbk + 1); ++_i3)
    ifrpbx(_i3) = 0;
  for (int _i5 = 1; _i5 <= jpspt; ++_i5)
    for (int _i4 = 1; _i4 <= (jptk + 1); ++_i4)
      ispt(_i4, _i5) = 0;
  for (int _i6 = 1; _i6 <= (jptk + 1); ++_i6)
    ifrptx(_i6) = 0;
  for (int _i8 = 1; _i8 <= jpspj; ++_i8)
    for (int _i7 = 1; _i7 <= (jppj + 1); ++_i7)
      ispj(_i7, _i8) = 0;
  for (int _i9 = 1; _i9 <= (jppj + 1); ++_i9)
    ifrpjx(_i9) = 0;
  for (int _i11 = 1; _i11 <= jpsph; ++_i11)
    for (int _i10 = 1; _i10 <= (jphk + 1); ++_i10)
      isph(_i10, _i11) = 0;
  for (int _i12 = 1; _i12 <= (jphk + 1); ++_i12)
    ifrphx(_i12) = 0;
  { const int _e13 = ntrf;
  for (jcspf = 1; jcspf <= _e13; ++jcspf) {
    { const int _e14 = jpspec;
    for (js = 1; js <= _e14; ++js) {
      if (((fstreq(std::string(family(js)), std::string(specf(jcspf)))) && (!fstreq(std::string(ctype(js)), std::string(jpif))))) {
        majors(jcspf) = js;
      }
      if ((fstreq(std::string(speci(js)), std::string(specf(jcspf))))) {
        majors(jcspf) = js;
      }
    } }
  } }
  { const int _e15 = jpspec;
  for (js = 1; js <= _e15; ++js) {
    moffam(js) = 0;
    madvtr(js) = 0;
    { const int _e16 = ntrf;
    for (jcspf = 1; jcspf <= _e16; ++jcspf) {
      if ((fstreq(std::string(family(js)), std::string(specf(jcspf))))) {
        moffam(js) = jcspf;
      }
      if ((fstreq(std::string(speci(js)), std::string(specf(jcspf))))) {
        madvtr(js) = jcspf;
      }
      if (((fstreq(std::string(family(js)), std::string(specf(jcspf)))) && (js > majors(jcspf)))) {
        throw std::runtime_error("asad_inrats: lines 444-452 not ported (not run in the BOMEX reference)");
      }
    } }
  } }
  nlmajmin(1) = 5;
  imajor = 0;
  iminor = 0;
  { const int _e17 = jpspec;
  for (js = 1; js <= _e17; ++js) {
    ifam = moffam(js);
    imaj = 0;
    if ((ifam != 0)) {
      throw std::runtime_error("asad_inrats: lines 466-473 not ported (not run in the BOMEX reference)");
    }
  } }
  nlmajmin(2) = ((nlmajmin(1) + imajor) - 1);
  nlmajmin(3) = (nlmajmin(1) + imajor);
  nlmajmin(4) = ((nlmajmin(3) + iminor) - 1);
  { const int _e18 = nlmajmin(2);
  for (j = nlmajmin(1); j <= _e18; ++j) {
    nlmajmin(j) = ilmaj(((j - nlmajmin(1)) + 1));
  } }
  { const int _e19 = nlmajmin(4);
  for (j = nlmajmin(3); j <= _e19; ++j) {
    nlmajmin(j) = ilmin(((j - nlmajmin(3)) + 1));
  } }
  if ((iadv != jpctr)) {
    throw std::runtime_error("asad_inrats: lines 487-494 not ported (not run in the BOMEX reference)");
  }
  if ((ispf != jpcspf)) {
    throw std::runtime_error("asad_inrats: lines 501-508 not ported (not run in the BOMEX reference)");
  }
  if (((mype == 0) && (printstatus >= prstatus_oper))) {
    throw std::runtime_error("asad_inrats: lines 516-575 not ported (not run in the BOMEX reference)");
  }
  if ((ratb_defs.size() != jpbk)) {
    throw std::runtime_error("asad_inrats: lines 584-587 not ported (not run in the BOMEX reference)");
  }
  icount = 1;
  { const int _e20 = jpbk;
  for (k = 1; k <= _e20; ++k) {
    spb(k, 1) = ratb_defs(k).react1;
    spb(k, 2) = ratb_defs(k).react2;
    spb(k, 3) = ratb_defs(k).prod1;
    spb(k, 4) = ratb_defs(k).prod2;
    spb(k, 5) = ratb_defs(k).prod3;
    spb(k, 6) = ratb_defs(k).prod4;
    ab(k, 1) = ratb_defs(k).k0;
    ab(k, 2) = ratb_defs(k).alpha;
    ab(k, 3) = ratb_defs(k).beta;
    if ((ratb_defs(k).pyield1 > 1e-18)) {
      ifrpbx(k) = icount;
      frpb(icount) = ratb_defs(k).pyield1;
      if ((!fstreq(std::string(spb(k, 4)), std::string(nullx)))) frpb((icount + 1)) = ratb_defs(k).pyield2;
      if ((!fstreq(std::string(spb(k, 5)), std::string(nullx)))) frpb((icount + 2)) = ratb_defs(k).pyield3;
      if ((!fstreq(std::string(spb(k, 6)), std::string(nullx)))) frpb((icount + 3)) = ratb_defs(k).pyield4;
      icount = (icount + 4);
    }
  } }
  { const int _e21 = jpbk;
  for (jb = 1; jb <= _e21; ++jb) {
    { const int _e22 = jpspec;
    for (js = 1; js <= _e22; ++js) {
      { const int _e23 = jpspb;
      for (jspb = 1; jspb <= _e23; ++jspb) {
        if ((fstreq(std::string(speci(js)), std::string(spb(jb, jspb))))) ispb(jb, jspb) = js;
      } }
    } }
  } }
  { const int _e24 = jpfrpb;
  for (jf = 1; jf <= _e24; ++jf) {
    frpx(jf) = frpb(jf);
  } }
  if ((ratt_defs.size() != jptk)) {
    throw std::runtime_error("asad_inrats: lines 629-632 not ported (not run in the BOMEX reference)");
  }
  icount = 1;
  { const int _e25 = jptk;
  for (k = 1; k <= _e25; ++k) {
    spt(k, 1) = ratt_defs(k).react1;
    spt(k, 2) = ratt_defs(k).react2;
    spt(k, 3) = ratt_defs(k).prod1;
    spt(k, 4) = ratt_defs(k).prod2;
    at(k, 1) = ratt_defs(k).f;
    at(k, 2) = ratt_defs(k).k1;
    at(k, 3) = ratt_defs(k).alpha1;
    at(k, 4) = ratt_defs(k).beta1;
    at(k, 5) = ratt_defs(k).k2;
    at(k, 6) = ratt_defs(k).alpha2;
    at(k, 7) = ratt_defs(k).beta2;
    if ((ratt_defs(k).pyield1 > 1e-18)) {
      throw std::runtime_error("asad_inrats: lines 648-651 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e26 = jptk;
  for (jt = 1; jt <= _e26; ++jt) {
    { const int _e27 = jpspec;
    for (js = 1; js <= _e27; ++js) {
      { const int _e28 = jpspt;
      for (jspt = 1; jspt <= _e28; ++jspt) {
        if ((fstreq(std::string(speci(js)), std::string(spt(jt, jspt))))) ispt(jt, jspt) = js;
      } }
    } }
  } }
  { const int _e29 = jpfrpt;
  for (jf = 1; jf <= _e29; ++jf) {
    ind = (jf + jpfrpb);
    frpx(ind) = frpt(jf);
  } }
  if ((ratj_defs.size() != jppj)) {
    throw std::runtime_error("asad_inrats: lines 676-679 not ported (not run in the BOMEX reference)");
  }
  icount = 1;
  { const int _e30 = jppj;
  for (k = 1; k <= _e30; ++k) {
    spj(k, 1) = ratj_defs(k).react1;
    spj(k, 2) = ratj_defs(k).react2;
    spj(k, 3) = ratj_defs(k).prod1;
    spj(k, 4) = ratj_defs(k).prod2;
    spj(k, 5) = ratj_defs(k).prod3;
    spj(k, 6) = ratj_defs(k).prod4;
    if ((ratj_defs(k).pyield1 > 1e-18)) {
      throw std::runtime_error("asad_inrats: lines 690-695 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e31 = jppj;
  for (jj = 1; jj <= _e31; ++jj) {
    { const int _e32 = jpspec;
    for (js = 1; js <= _e32; ++js) {
      { const int _e33 = jpspj;
      for (jspj = 1; jspj <= _e33; ++jspj) {
        if ((fstreq(std::string(speci(js)), std::string(spj(jj, jspj))))) ispj(jj, jspj) = js;
      } }
    } }
  } }
  { const int _e34 = jpfrpj;
  for (jf = 1; jf <= _e34; ++jf) {
    ind = ((jf + jpfrpb) + jpfrpt);
    frpx(ind) = frpj(jf);
  } }
  if ((jphk > 0)) {
    if ((rath_defs.size() != jphk)) {
      throw std::runtime_error("asad_inrats: lines 721-724 not ported (not run in the BOMEX reference)");
    }
    icount = 1;
    { const int _e35 = jphk;
    for (k = 1; k <= _e35; ++k) {
      sph(k, 1) = rath_defs(k).react1;
      sph(k, 2) = rath_defs(k).react2;
      sph(k, 3) = rath_defs(k).prod1;
      sph(k, 4) = rath_defs(k).prod2;
      sph(k, 5) = rath_defs(k).prod3;
      sph(k, 6) = rath_defs(k).prod4;
      if ((rath_defs(k).pyield1 > 1e-18)) {
        throw std::runtime_error("asad_inrats: lines 735-740 not ported (not run in the BOMEX reference)");
      }
    } }
    { const int _e36 = jphk;
    for (jh = 1; jh <= _e36; ++jh) {
      { const int _e37 = jpspec;
      for (js = 1; js <= _e37; ++js) {
        { const int _e38 = jpsph;
        for (jsph = 1; jsph <= _e38; ++jsph) {
          if ((fstreq(std::string(speci(js)), std::string(sph(jh, jsph))))) isph(jh, jsph) = js;
        } }
      } }
    } }
    { const int _e39 = jpfrph;
    for (jf = 1; jf <= _e39; ++jf) {
      ind = (((jf + jpfrpb) + jpfrpt) + jpfrpj);
      frpx(ind) = frph(jf);
    } }
  }
  nuni = 0;
  { const int _e40 = jpbk;
  for (jr = 1; jr <= _e40; ++jr) {
    if ((ispb(jr, 2) == 0)) {
      throw std::runtime_error("asad_inrats: lines 770-775 not ported (not run in the BOMEX reference)");
    }
  } }
  { const int _e41 = jptk;
  for (jr = 1; jr <= _e41; ++jr) {
    if ((ispt(jr, 2) == 0)) {
      nuni = (nuni + 1);
      ntrkx(jr) = nuni;
      { const int _e42 = jpspt;
      for (jp = 1; jp <= _e42; ++jp) {
        nspi(nuni, jp) = ispt(jr, jp);
      } }
      if ((ifrptx(jr) != 0)) nfrpx(nuni) = (ifrptx(jr) + jpfrpb);
    }
  } }
  { const int _e43 = jppj;
  for (jr = 1; jr <= _e43; ++jr) {
    if ((ispj(jr, 2) == 0)) {
      nuni = (nuni + 1);
      nprkx(jr) = nuni;
      { const int _e44 = jpspj;
      for (jp = 1; jp <= _e44; ++jp) {
        nspi(nuni, jp) = ispj(jr, jp);
      } }
      if ((ifrpjx(jr) != 0)) nfrpx(nuni) = ((ifrpjx(jr) + jpfrpb) + jpfrpt);
    }
  } }
  if ((jphk > 0)) {
    { const int _e45 = jphk;
    for (jr = 1; jr <= _e45; ++jr) {
      if ((isph(jr, 2) == 0)) {
        throw std::runtime_error("asad_inrats: lines 804-810 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  ix = nuni;
  { const int _e46 = jpbk;
  for (jr = 1; jr <= _e46; ++jr) {
    if ((ispb(jr, 2) != 0)) {
      ix = (ix + 1);
      nbrkx(jr) = ix;
      { const int _e47 = jpspb;
      for (jp = 1; jp <= _e47; ++jp) {
        nspi(ix, jp) = ispb(jr, jp);
      } }
      if ((ifrpbx(jr) != 0)) nfrpx(ix) = ifrpbx(jr);
    }
  } }
  { const int _e48 = jptk;
  for (jr = 1; jr <= _e48; ++jr) {
    if ((ispt(jr, 2) != 0)) {
      ix = (ix + 1);
      ntrkx(jr) = ix;
      { const int _e49 = jpspt;
      for (jp = 1; jp <= _e49; ++jp) {
        nspi(ix, jp) = ispt(jr, jp);
      } }
      if ((ifrptx(jr) != 0)) nfrpx(ix) = (ifrptx(jr) + jpfrpb);
    }
  } }
  { const int _e50 = jppj;
  for (jr = 1; jr <= _e50; ++jr) {
    if ((ispj(jr, 2) != 0)) {
      throw std::runtime_error("asad_inrats: lines 843-848 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((jphk > 0)) {
    { const int _e51 = jphk;
    for (jr = 1; jr <= _e51; ++jr) {
      if ((isph(jr, 2) != 0)) {
        ix = (ix + 1);
        nhrkx(jr) = ix;
        { const int _e52 = jpsph;
        for (jp = 1; jp <= _e52; ++jp) {
          nspi(ix, jp) = isph(jr, jp);
        } }
        if ((ifrphx(jr) != 0)) nfrpx(ix) = (((ifrphx(jr) + jpfrpb) + jpfrpt) + jpfrpj);
      }
    } }
  }
  if ((ix != jpnr)) {
    throw std::runtime_error("asad_inrats: lines 867-878 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
