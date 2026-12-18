// asad_cinit (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_cinit.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/asad_inrats.hpp"
#include "physics/ukca/gen/asad_setsteady.hpp"
#include "physics/ukca/gen/asad_inix.hpp"
#include "physics/ukca/gen/asad_inijac.hpp"
#include "physics/ukca/gen/ukca_inwdep.hpp"
#include "physics/ukca/gen/ukca_inddep.hpp"

namespace lfric::physics::uk {

// asad_cinit (asad_cinit.f90 lines 70-374)
void asad_cinit() {
  using asad_mod::cdt;
  using asad_mod::ctype;
  using asad_mod::dpd;
  using asad_mod::dpw;
  using asad_mod::ej;
  using asad_mod::emr;
  using asad_mod::f;
  using asad_mod::fdot;
  using asad_mod::frpb;
  using asad_mod::frph;
  using asad_mod::frpj;
  using asad_mod::frpt;
  using asad_mod::frpx;
  using asad_mod::jpfrpx;
  using asad_mod::jppjac;
  using asad_mod::kfphot;
  using asad_mod::ldepd;
  using asad_mod::ldepw;
  using asad_mod::linfam;
  using asad_mod::ljacx;
  using asad_mod::method;
  using asad_mod::nbrkx;
  using asad_mod::ncsteps;
  using asad_mod::ndepd;
  using asad_mod::ndepw;
  using asad_mod::nfphot;
  using asad_mod::nfrpx;
  using asad_mod::ngrp;
  using asad_mod::nhrkx;
  using asad_mod::nit0;
  using asad_mod::nitfg;
  using asad_mod::nitnr;
  using asad_mod::njacx1;
  using asad_mod::njacx2;
  using asad_mod::njacx3;
  using asad_mod::njcgrp;
  using asad_mod::nlall;
  using asad_mod::nldepd;
  using asad_mod::nldepw;
  using asad_mod::nldepx;
  using asad_mod::nlf;
  using asad_mod::nlmajmin;
  using asad_mod::nlstst;
  using asad_mod::nmpjac;
  using asad_mod::nmsjac;
  using asad_mod::nmzjac;
  using asad_mod::npdfr;
  using asad_mod::npjac1;
  using asad_mod::nprdx1;
  using asad_mod::nprdx2;
  using asad_mod::nprdx3;
  using asad_mod::nprkx;
  using asad_mod::nsjac1;
  using asad_mod::nspi;
  using asad_mod::ntabfp;
  using asad_mod::ntabpd;
  using asad_mod::ntrkx;
  using asad_mod::nzjac1;
  using asad_mod::peps;
  using asad_mod::prk;
  using asad_mod::prod;
  using asad_mod::rk;
  using asad_mod::slos;
  using asad_mod::spb;
  using asad_mod::sph;
  using asad_mod::spj;
  using asad_mod::spt;
  using asad_mod::y;
  using asad_mod::ydot;
  using asad_mod::ztabpd;
  using asad_mod::nrsteps_max;
  using asad_mod::jpspec;
  using asad_mod::jpcspf;
  using asad_mod::jpnr;
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::int_method_nr;
  using ukca_config_specification_mod::int_method_be_explicit;
  using umprintmgr::ummessage;
  const int nit0_max = 50;
  const int nitfg_max = 50;
  const int nitnr_max = 50;
  const std::string nullx = "          ";
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_CINIT";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int jp = uninit_value<int>();
  [[maybe_unused]] int js = uninit_value<int>();
  [[maybe_unused]] int jx = uninit_value<int>();
  [[maybe_unused]] int jpnpx3 = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A2<int> errcodes(1, jpspec, 1, 2);
  [[maybe_unused]] double sfmin = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ljacx = true;
  jpnpx3 = (((jpnr / ((3 * 3)))) + (3 * 3));
  if ((method != int_method_be_explicit)) {
    if (((ukca_config.nrsteps < 0) || (ukca_config.nrsteps > nrsteps_max))) {
      throw std::runtime_error("asad_cinit: lines 145-148 not ported (not run in the BOMEX reference)");
    }
    if (((nit0 < 0) || (nit0 > nit0_max))) {
      throw std::runtime_error("asad_cinit: lines 152-155 not ported (not run in the BOMEX reference)");
    }
    if (((nitfg < 0) || (nitfg > nitfg_max))) {
      throw std::runtime_error("asad_cinit: lines 159-162 not ported (not run in the BOMEX reference)");
    }
    if (((nitnr < 0) || (nitnr > nitnr_max))) {
      throw std::runtime_error("asad_cinit: lines 166-169 not ported (not run in the BOMEX reference)");
    }
  }
  if (((kfphot < 0) && (std::abs(kfphot) > static_cast<int>(ukca_config.timestep)))) {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    nfphot = 0;
  } else if (((kfphot > 0) && (kfphot > ncsteps))) {
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
    nfphot = 0;
  } else if ((kfphot < 0)) {
    nfphot = static_cast<int>((std::abs(kfphot) / cdt));
  } else {
    nfphot = kfphot;
  }
  sfmin = std::numeric_limits<double>::min();
  sfmin = 1.0e-306;  // hand: the reference build folds 10.0**(INT(LOG10(TINY(1.0)))+1) exactly
  peps = (1.0e19 * sfmin);
  for (int _i2 = f.lb(2); _i2 <= f.ub(2); ++_i2)
    for (int _i1 = f.lb(1); _i1 <= f.ub(1); ++_i1)
      f(_i1, _i2) = 0.0;
  for (int _i4 = fdot.lb(2); _i4 <= fdot.ub(2); ++_i4)
    for (int _i3 = fdot.lb(1); _i3 <= fdot.ub(1); ++_i3)
      fdot(_i3, _i4) = 0.0;
  for (int _i6 = ej.lb(2); _i6 <= ej.ub(2); ++_i6)
    for (int _i5 = ej.lb(1); _i5 <= ej.ub(1); ++_i5)
      ej(_i5, _i6) = 0.0;
  for (int _i8 = linfam.lb(2); _i8 <= linfam.ub(2); ++_i8)
    for (int _i7 = linfam.lb(1); _i7 <= linfam.ub(1); ++_i7)
      linfam(_i7, _i8) = false;
  for (int _i10 = y.lb(2); _i10 <= y.ub(2); ++_i10)
    for (int _i9 = y.lb(1); _i9 <= y.ub(1); ++_i9)
      y(_i9, _i10) = 0.0;
  for (int _i12 = ydot.lb(2); _i12 <= ydot.ub(2); ++_i12)
    for (int _i11 = ydot.lb(1); _i11 <= ydot.ub(1); ++_i11)
      ydot(_i11, _i12) = 0.0;
  for (int _i14 = prod.lb(2); _i14 <= prod.ub(2); ++_i14)
    for (int _i13 = prod.lb(1); _i13 <= prod.ub(1); ++_i13)
      prod(_i13, _i14) = 0.0;
  for (int _i16 = slos.lb(2); _i16 <= slos.ub(2); ++_i16)
    for (int _i15 = slos.lb(1); _i15 <= slos.ub(1); ++_i15)
      slos(_i15, _i16) = 0.0;
  for (int _i18 = dpd.lb(2); _i18 <= dpd.ub(2); ++_i18)
    for (int _i17 = dpd.lb(1); _i17 <= dpd.ub(1); ++_i17)
      dpd(_i17, _i18) = 0.0;
  for (int _i20 = dpw.lb(2); _i20 <= dpw.ub(2); ++_i20)
    for (int _i19 = dpw.lb(1); _i19 <= dpw.ub(1); ++_i19)
      dpw(_i19, _i20) = 0.0;
  for (int _i22 = emr.lb(2); _i22 <= emr.ub(2); ++_i22)
    for (int _i21 = emr.lb(1); _i21 <= emr.ub(1); ++_i21)
      emr(_i21, _i22) = 0.0;
  for (int _i24 = rk.lb(2); _i24 <= rk.ub(2); ++_i24)
    for (int _i23 = rk.lb(1); _i23 <= rk.ub(1); ++_i23)
      rk(_i23, _i24) = 0.0;
  for (int _i26 = prk.lb(2); _i26 <= prk.ub(2); ++_i26)
    for (int _i25 = prk.lb(1); _i25 <= prk.ub(1); ++_i25)
      prk(_i25, _i26) = 0.0;
  for (int _i28 = nspi.lb(2); _i28 <= nspi.ub(2); ++_i28)
    for (int _i27 = nspi.lb(1); _i27 <= nspi.ub(1); ++_i27)
      nspi(_i27, _i28) = 0;
  { const int _e29 = jpspec;
  for (js = 1; js <= _e29; ++js) {
    ngrp(js, 1) = 0;
    ngrp(js, 2) = 0;
    ngrp(js, 3) = 0;
    nprdx2(1, js) = 0;
    nprdx2(2, js) = 0;
    nprdx1(js) = 0;
    ngrp((js + jpspec), 1) = 0;
    ngrp((js + jpspec), 2) = 0;
    ngrp((js + jpspec), 3) = 0;
    nprdx2(1, (js + jpspec)) = 0;
    nprdx2(2, (js + jpspec)) = 0;
    nprdx1((js + jpspec)) = 0;
    nlall(js) = 0;
    nlstst(js) = 0;
    nlf(js) = 0;
    nlmajmin(js) = 0;
    nldepd(js) = 0;
    nldepw(js) = 0;
  } }
  { const int _e30 = (jpspec + 6);
  for (js = 1; js <= _e30; ++js) {
    nldepx(js) = 0;
  } }
  { const int _e31 = (2 * jpspec);
  for (js = 1; js <= _e31; ++js) {
    { const int _e32 = jpnpx3;
    for (jx = 1; jx <= _e32; ++jx) {
      nprdx3(1, jx, js) = 0;
      nprdx3(2, jx, js) = 0;
      nprdx3(3, jx, js) = 0;
    } }
  } }
  for (int _i33 = nbrkx.lb(1); _i33 <= nbrkx.ub(1); ++_i33)
    nbrkx(_i33) = 0;
  for (int _i34 = ntrkx.lb(1); _i34 <= ntrkx.ub(1); ++_i34)
    ntrkx(_i34) = 0;
  for (int _i35 = nprkx.lb(1); _i35 <= nprkx.ub(1); ++_i35)
    nprkx(_i35) = 0;
  for (int _i36 = nhrkx.lb(1); _i36 <= nhrkx.ub(1); ++_i36)
    nhrkx(_i36) = 0;
  for (int _i38 = njacx3.lb(3); _i38 <= njacx3.ub(3); ++_i38)
    for (int _i37 = njacx3.lb(2); _i37 <= njacx3.ub(2); ++_i37)
      njacx3(1, _i37, _i38) = 0;
  for (int _i40 = njacx3.lb(3); _i40 <= njacx3.ub(3); ++_i40)
    for (int _i39 = njacx3.lb(2); _i39 <= njacx3.ub(2); ++_i39)
      njacx3(2, _i39, _i40) = 0;
  for (int _i42 = njacx3.lb(3); _i42 <= njacx3.ub(3); ++_i42)
    for (int _i41 = njacx3.lb(2); _i41 <= njacx3.ub(2); ++_i41)
      njacx3(3, _i41, _i42) = 0;
  for (int _i43 = njcgrp.lb(1); _i43 <= njcgrp.ub(1); ++_i43)
    njcgrp(_i43, 1) = 0;
  for (int _i44 = njcgrp.lb(1); _i44 <= njcgrp.ub(1); ++_i44)
    njcgrp(_i44, 2) = 0;
  for (int _i45 = njcgrp.lb(1); _i45 <= njcgrp.ub(1); ++_i45)
    njcgrp(_i45, 3) = 0;
  for (int _i46 = njacx2.lb(2); _i46 <= njacx2.ub(2); ++_i46)
    njacx2(1, _i46) = 0;
  for (int _i47 = njacx2.lb(2); _i47 <= njacx2.ub(2); ++_i47)
    njacx2(2, _i47) = 0;
  for (int _i48 = njacx1.lb(1); _i48 <= njacx1.ub(1); ++_i48)
    njacx1(_i48) = 0;
  { const int _e49 = jpcspf;
  for (jc = 1; jc <= _e49; ++jc) {
    nmpjac(jc) = 0;
    { const int _e50 = jppjac;
    for (jp = 1; jp <= _e50; ++jp) {
      npjac1(jp, jc) = 0;
    } }
  } }
  for (int _i52 = spb.lb(2); _i52 <= spb.ub(2); ++_i52)
    for (int _i51 = spb.lb(1); _i51 <= spb.ub(1); ++_i51)
      spb(_i51, _i52) = nullx;
  for (int _i54 = spt.lb(2); _i54 <= spt.ub(2); ++_i54)
    for (int _i53 = spt.lb(1); _i53 <= spt.ub(1); ++_i53)
      spt(_i53, _i54) = nullx;
  for (int _i56 = spj.lb(2); _i56 <= spj.ub(2); ++_i56)
    for (int _i55 = spj.lb(1); _i55 <= spj.ub(1); ++_i55)
      spj(_i55, _i56) = nullx;
  for (int _i58 = sph.lb(2); _i58 <= sph.ub(2); ++_i58)
    for (int _i57 = sph.lb(1); _i57 <= sph.ub(1); ++_i57)
      sph(_i57, _i58) = nullx;
  for (int _i59 = frpb.lb(1); _i59 <= frpb.ub(1); ++_i59)
    frpb(_i59) = 0.0;
  for (int _i60 = frpt.lb(1); _i60 <= frpt.ub(1); ++_i60)
    frpt(_i60) = 0.0;
  for (int _i61 = frpj.lb(1); _i61 <= frpj.ub(1); ++_i61)
    frpj(_i61) = 0.0;
  for (int _i62 = frph.lb(1); _i62 <= frph.ub(1); ++_i62)
    frph(_i62) = 0.0;
  for (int _i63 = frpx.lb(1); _i63 <= frpx.ub(1); ++_i63)
    frpx(_i63) = 0.0;
  for (int _i64 = nfrpx.lb(1); _i64 <= nfrpx.ub(1); ++_i64)
    nfrpx(_i64) = 0;
  for (int _i65 = 1; _i65 <= jpfrpx; ++_i65)
    ntabfp(_i65, 1) = 0;
  for (int _i66 = 1; _i66 <= jpfrpx; ++_i66)
    ntabfp(_i66, 2) = 0;
  for (int _i67 = 1; _i67 <= jpfrpx; ++_i67)
    ntabfp(_i67, 3) = 0;
  for (int _i68 = nmzjac.lb(1); _i68 <= nmzjac.ub(1); ++_i68)
    nmzjac(_i68) = 0;
  for (int _i69 = nmsjac.lb(1); _i69 <= nmsjac.ub(1); ++_i69)
    nmsjac(_i69) = 0;
  for (int _i71 = nzjac1.lb(2); _i71 <= nzjac1.ub(2); ++_i71)
    for (int _i70 = nzjac1.lb(1); _i70 <= nzjac1.ub(1); ++_i70)
      nzjac1(_i70, _i71) = 0;
  for (int _i73 = nsjac1.lb(2); _i73 <= nsjac1.ub(2); ++_i73)
    for (int _i72 = nsjac1.lb(1); _i72 <= nsjac1.ub(1); ++_i72)
      nsjac1(_i72, _i73) = 0;
  for (int _i75 = ntabpd.lb(2); _i75 <= ntabpd.ub(2); ++_i75)
    for (int _i74 = ntabpd.lb(1); _i74 <= ntabpd.ub(1); ++_i74)
      ntabpd(_i74, _i75) = 0;
  for (int _i77 = ztabpd.lb(2); _i77 <= ztabpd.ub(2); ++_i77)
    for (int _i76 = ztabpd.lb(1); _i76 <= ztabpd.ub(1); ++_i76)
      ztabpd(_i76, _i77) = 0.0;
  for (int _i79 = npdfr.lb(2); _i79 <= npdfr.ub(2); ++_i79)
    for (int _i78 = npdfr.lb(1); _i78 <= npdfr.ub(1); ++_i78)
      npdfr(_i78, _i79) = 0;
  asad_inrats();
  for (int _i81 = 1; _i81 <= 2; ++_i81)
    for (int _i80 = 1; _i80 <= jpspec; ++_i80)
      errcodes(_i80, _i81) = 0;
  { const int _e82 = jpspec;
  for (js = 1; js <= _e82; ++js) {
    if ((ldepd(js) && (fstreq(std::string(fsubstr(ctype(js), 1, 1)), std::string("C"))))) {
      errcodes(js, 1) = js;
    }
    if ((ldepw(js) && (fstreq(std::string(fsubstr(ctype(js), 1, 1)), std::string("C"))))) {
      errcodes(js, 2) = js;
    }
  } }
  if ([&]() { for (int _i83 = 1; _i83 <= jpspec; ++_i83) for (int _i84 = 1; _i84 <= 2; ++_i84) if ((errcodes(_i83, _i84) != 0)) return true; return false; }()) {
    throw std::runtime_error("asad_cinit: lines 329-337 not ported (not run in the BOMEX reference)");
  }
  if ((method == int_method_nr)) {
    asad_setsteady();
  }
  if ((method >= 10)) {
    throw std::runtime_error("asad_cinit: lines 346-357 not ported (not run in the BOMEX reference)");
  }
  asad_inix();
  asad_inijac();
  if ((ndepw != 0)) ukca_inwdep();
  if ((ndepd != 0)) ukca_inddep();
  return;
}

}  // namespace lfric::physics::uk
