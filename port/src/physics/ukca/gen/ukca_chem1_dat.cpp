// ukca_chem1_dat (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_chem1_dat.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_chem_offline.hpp"
#include "physics/ukca/modules/ukca_chem_defs_mod.hpp"
#include "physics/ukca/gen/ukca_chem_master.hpp"

namespace lfric::physics::uk {

// ukca_chem1_init (ukca_chem1_dat.f90 lines 574-973)
void ukca_chem1_init() {
  using ukca_config_specification_mod::ukca_config;
  using asad_mod::ct_k298;
  using asad_mod::ct_dhr;
  using asad_mod::ct_kd298;
  using asad_mod::ct_ddhr;
  using asad_mod::ih_o3_const;
  using asad_mod::jddept;
  using asad_mod::jddepc;
  using asad_mod::jpeq;
  using asad_mod::jpspec;
  using asad_mod::jpbk;
  using asad_mod::jphk;
  using asad_mod::jppj;
  using asad_mod::jptk;
  using asad_mod::jpdd;
  using asad_mod::jpdw;
  using ukca_chem_offline::nwet_constant;
  using ukca_chem_defs_mod::chch_defs;
  using ukca_chem_defs_mod::ratb_defs;
  using ukca_chem_defs_mod::rath_defs;
  using ukca_chem_defs_mod::ratj_defs;
  using ukca_chem_defs_mod::ratt_defs;
  using ukca_chem_defs_mod::depvel_defs;
  using ukca_chem_defs_mod::henry_defs;
  using ukca_chem_defs_mod::chch_defs_new;
  using ukca_chem_defs_mod::ratb_defs_new;
  using ukca_chem_defs_mod::rath_defs_new;
  using ukca_chem_defs_mod::ratj_defs_new;
  using ukca_chem_defs_mod::ratt_defs_new;
  using ukca_chem_defs_mod::depvel_defs_new;
  using ukca_chem_defs_mod::henry_defs_new;
  const int ichem_ver132 = 132;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHEM1_INIT";
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] A1<int> isizes(1, 7);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!(((((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_tropisop) || ukca_config.l_ukca_offline) || ukca_config.l_ukca_cristrat)))) {
    if ((!chch_defs.allocated())) chch_defs = A1<chch_t>(1, jpspec);
    if ((!ratb_defs.allocated())) ratb_defs = A1<ratb_t>(1, jpbk);
    if ((!rath_defs.allocated())) rath_defs = A1<rath_t>(1, jphk);
    if ((!ratj_defs.allocated())) ratj_defs = A1<ratj_t>(1, jppj);
    if ((!ratt_defs.allocated())) ratt_defs = A1<ratt_t>(1, jptk);
    if ((!depvel_defs.allocated())) depvel_defs = A3<double>(1, jddept, 1, jddepc, 1, jpdd);
    if ((!henry_defs.allocated())) henry_defs = A2<double>(1, 6, 1, jpdw);
  }
  if (ukca_config.l_ukca_trop) {
    throw std::runtime_error("ukca_chem1_init: lines 616-630 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_raq) {
    throw std::runtime_error("ukca_chem1_init: lines 632-647 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_raqaero) {
    throw std::runtime_error("ukca_chem1_init: lines 649-663 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_aerchem) {
    throw std::runtime_error("ukca_chem1_init: lines 665-679 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_stratcfc) {
    throw std::runtime_error("ukca_chem1_init: lines 681-683 not ported (not run in the BOMEX reference)");
  } else if (ukca_config.l_ukca_offline_be) {
    throw std::runtime_error("ukca_chem1_init: lines 685-700 not ported (not run in the BOMEX reference)");
  } else if ((!ukca_config.l_ukca_chem)) {
  } else if (((((ukca_config.l_ukca_strat || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_tropisop) || ukca_config.l_ukca_offline) || ukca_config.l_ukca_cristrat)) {
    ukca_chem_master();
    if ((!chch_defs.allocated())) chch_defs = A1<chch_t>(1, jpspec);
    if ((!ratb_defs.allocated())) ratb_defs = A1<ratb_t>(1, jpbk);
    if ((!rath_defs.allocated())) rath_defs = A1<rath_t>(1, jphk);
    if ((!ratj_defs.allocated())) ratj_defs = A1<ratj_t>(1, jppj);
    if ((!ratt_defs.allocated())) ratt_defs = A1<ratt_t>(1, jptk);
    if ((!depvel_defs.allocated())) depvel_defs = A3<double>(1, jddept, 1, jddepc, 1, jpdd);
    if ((!henry_defs.allocated())) henry_defs = A2<double>(1, 6, 1, jpdw);
    for (int _i1 = chch_defs.lb(1); _i1 <= chch_defs.ub(1); ++_i1)
      chch_defs(_i1).item_no = chch_defs_new((_i1 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).item_no;
    for (int _i2 = chch_defs.lb(1); _i2 <= chch_defs.ub(1); ++_i2)
      chch_defs(_i2).speci = chch_defs_new((_i2 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).speci;
    for (int _i3 = chch_defs.lb(1); _i3 <= chch_defs.ub(1); ++_i3)
      chch_defs(_i3).nodd = chch_defs_new((_i3 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).nodd;
    for (int _i4 = chch_defs.lb(1); _i4 <= chch_defs.ub(1); ++_i4)
      chch_defs(_i4).ctype = chch_defs_new((_i4 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).ctype;
    for (int _i5 = chch_defs.lb(1); _i5 <= chch_defs.ub(1); ++_i5)
      chch_defs(_i5).family = chch_defs_new((_i5 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).family;
    for (int _i6 = chch_defs.lb(1); _i6 <= chch_defs.ub(1); ++_i6)
      chch_defs(_i6).switch1 = chch_defs_new((_i6 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).switch1;
    for (int _i7 = chch_defs.lb(1); _i7 <= chch_defs.ub(1); ++_i7)
      chch_defs(_i7).switch2 = chch_defs_new((_i7 - (chch_defs.lb(1)) + (chch_defs_new.lb(1)))).switch2;
    for (int _i8 = ratb_defs.lb(1); _i8 <= ratb_defs.ub(1); ++_i8)
      ratb_defs(_i8).react1 = ratb_defs_new((_i8 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).react1;
    for (int _i9 = ratb_defs.lb(1); _i9 <= ratb_defs.ub(1); ++_i9)
      ratb_defs(_i9).react2 = ratb_defs_new((_i9 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).react2;
    for (int _i10 = ratb_defs.lb(1); _i10 <= ratb_defs.ub(1); ++_i10)
      ratb_defs(_i10).prod1 = ratb_defs_new((_i10 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).prod1;
    for (int _i11 = ratb_defs.lb(1); _i11 <= ratb_defs.ub(1); ++_i11)
      ratb_defs(_i11).prod2 = ratb_defs_new((_i11 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).prod2;
    for (int _i12 = ratb_defs.lb(1); _i12 <= ratb_defs.ub(1); ++_i12)
      ratb_defs(_i12).prod3 = ratb_defs_new((_i12 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).prod3;
    for (int _i13 = ratb_defs.lb(1); _i13 <= ratb_defs.ub(1); ++_i13)
      ratb_defs(_i13).prod4 = ratb_defs_new((_i13 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).prod4;
    for (int _i14 = ratb_defs.lb(1); _i14 <= ratb_defs.ub(1); ++_i14)
      ratb_defs(_i14).pyield1 = ratb_defs_new((_i14 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).pyield1;
    for (int _i15 = ratb_defs.lb(1); _i15 <= ratb_defs.ub(1); ++_i15)
      ratb_defs(_i15).pyield2 = ratb_defs_new((_i15 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).pyield2;
    for (int _i16 = ratb_defs.lb(1); _i16 <= ratb_defs.ub(1); ++_i16)
      ratb_defs(_i16).pyield3 = ratb_defs_new((_i16 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).pyield3;
    for (int _i17 = ratb_defs.lb(1); _i17 <= ratb_defs.ub(1); ++_i17)
      ratb_defs(_i17).pyield4 = ratb_defs_new((_i17 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).pyield4;
    for (int _i18 = ratb_defs.lb(1); _i18 <= ratb_defs.ub(1); ++_i18)
      ratb_defs(_i18).k0 = ratb_defs_new((_i18 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).k0;
    for (int _i19 = ratb_defs.lb(1); _i19 <= ratb_defs.ub(1); ++_i19)
      ratb_defs(_i19).alpha = ratb_defs_new((_i19 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).alpha;
    for (int _i20 = ratb_defs.lb(1); _i20 <= ratb_defs.ub(1); ++_i20)
      ratb_defs(_i20).beta = ratb_defs_new((_i20 - (ratb_defs.lb(1)) + (ratb_defs_new.lb(1)))).beta;
    for (int _i21 = ratt_defs.lb(1); _i21 <= ratt_defs.ub(1); ++_i21)
      ratt_defs(_i21).react1 = ratt_defs_new((_i21 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).react1;
    for (int _i22 = ratt_defs.lb(1); _i22 <= ratt_defs.ub(1); ++_i22)
      ratt_defs(_i22).react2 = ratt_defs_new((_i22 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).react2;
    for (int _i23 = ratt_defs.lb(1); _i23 <= ratt_defs.ub(1); ++_i23)
      ratt_defs(_i23).prod1 = ratt_defs_new((_i23 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).prod1;
    for (int _i24 = ratt_defs.lb(1); _i24 <= ratt_defs.ub(1); ++_i24)
      ratt_defs(_i24).prod2 = ratt_defs_new((_i24 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).prod2;
    for (int _i25 = ratt_defs.lb(1); _i25 <= ratt_defs.ub(1); ++_i25)
      ratt_defs(_i25).pyield1 = ratt_defs_new((_i25 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).pyield1;
    for (int _i26 = ratt_defs.lb(1); _i26 <= ratt_defs.ub(1); ++_i26)
      ratt_defs(_i26).pyield2 = ratt_defs_new((_i26 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).pyield2;
    for (int _i27 = ratt_defs.lb(1); _i27 <= ratt_defs.ub(1); ++_i27)
      ratt_defs(_i27).k1 = ratt_defs_new((_i27 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).k1;
    for (int _i28 = ratt_defs.lb(1); _i28 <= ratt_defs.ub(1); ++_i28)
      ratt_defs(_i28).alpha1 = ratt_defs_new((_i28 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).alpha1;
    for (int _i29 = ratt_defs.lb(1); _i29 <= ratt_defs.ub(1); ++_i29)
      ratt_defs(_i29).beta1 = ratt_defs_new((_i29 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).beta1;
    for (int _i30 = ratt_defs.lb(1); _i30 <= ratt_defs.ub(1); ++_i30)
      ratt_defs(_i30).k2 = ratt_defs_new((_i30 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).k2;
    for (int _i31 = ratt_defs.lb(1); _i31 <= ratt_defs.ub(1); ++_i31)
      ratt_defs(_i31).alpha2 = ratt_defs_new((_i31 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).alpha2;
    for (int _i32 = ratt_defs.lb(1); _i32 <= ratt_defs.ub(1); ++_i32)
      ratt_defs(_i32).beta2 = ratt_defs_new((_i32 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).beta2;
    for (int _i33 = ratt_defs.lb(1); _i33 <= ratt_defs.ub(1); ++_i33)
      ratt_defs(_i33).f = ratt_defs_new((_i33 - (ratt_defs.lb(1)) + (ratt_defs_new.lb(1)))).f;
    for (int _i34 = ratj_defs.lb(1); _i34 <= ratj_defs.ub(1); ++_i34)
      ratj_defs(_i34).react1 = ratj_defs_new((_i34 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).react1;
    for (int _i35 = ratj_defs.lb(1); _i35 <= ratj_defs.ub(1); ++_i35)
      ratj_defs(_i35).react2 = ratj_defs_new((_i35 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).react2;
    for (int _i36 = ratj_defs.lb(1); _i36 <= ratj_defs.ub(1); ++_i36)
      ratj_defs(_i36).prod1 = ratj_defs_new((_i36 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).prod1;
    for (int _i37 = ratj_defs.lb(1); _i37 <= ratj_defs.ub(1); ++_i37)
      ratj_defs(_i37).prod2 = ratj_defs_new((_i37 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).prod2;
    for (int _i38 = ratj_defs.lb(1); _i38 <= ratj_defs.ub(1); ++_i38)
      ratj_defs(_i38).prod3 = ratj_defs_new((_i38 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).prod3;
    for (int _i39 = ratj_defs.lb(1); _i39 <= ratj_defs.ub(1); ++_i39)
      ratj_defs(_i39).prod4 = ratj_defs_new((_i39 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).prod4;
    for (int _i40 = ratj_defs.lb(1); _i40 <= ratj_defs.ub(1); ++_i40)
      ratj_defs(_i40).pyield1 = ratj_defs_new((_i40 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).pyield1;
    for (int _i41 = ratj_defs.lb(1); _i41 <= ratj_defs.ub(1); ++_i41)
      ratj_defs(_i41).pyield2 = ratj_defs_new((_i41 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).pyield2;
    for (int _i42 = ratj_defs.lb(1); _i42 <= ratj_defs.ub(1); ++_i42)
      ratj_defs(_i42).pyield3 = ratj_defs_new((_i42 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).pyield3;
    for (int _i43 = ratj_defs.lb(1); _i43 <= ratj_defs.ub(1); ++_i43)
      ratj_defs(_i43).pyield4 = ratj_defs_new((_i43 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).pyield4;
    for (int _i44 = ratj_defs.lb(1); _i44 <= ratj_defs.ub(1); ++_i44)
      ratj_defs(_i44).jfacta = ratj_defs_new((_i44 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).jfacta;
    for (int _i45 = ratj_defs.lb(1); _i45 <= ratj_defs.ub(1); ++_i45)
      ratj_defs(_i45).fname = ratj_defs_new((_i45 - (ratj_defs.lb(1)) + (ratj_defs_new.lb(1)))).fname;
    for (int _i46 = rath_defs.lb(1); _i46 <= rath_defs.ub(1); ++_i46)
      rath_defs(_i46).react1 = rath_defs_new((_i46 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).react1;
    for (int _i47 = rath_defs.lb(1); _i47 <= rath_defs.ub(1); ++_i47)
      rath_defs(_i47).react2 = rath_defs_new((_i47 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).react2;
    for (int _i48 = rath_defs.lb(1); _i48 <= rath_defs.ub(1); ++_i48)
      rath_defs(_i48).prod1 = rath_defs_new((_i48 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).prod1;
    for (int _i49 = rath_defs.lb(1); _i49 <= rath_defs.ub(1); ++_i49)
      rath_defs(_i49).prod2 = rath_defs_new((_i49 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).prod2;
    for (int _i50 = rath_defs.lb(1); _i50 <= rath_defs.ub(1); ++_i50)
      rath_defs(_i50).prod3 = rath_defs_new((_i50 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).prod3;
    for (int _i51 = rath_defs.lb(1); _i51 <= rath_defs.ub(1); ++_i51)
      rath_defs(_i51).prod4 = rath_defs_new((_i51 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).prod4;
    for (int _i52 = rath_defs.lb(1); _i52 <= rath_defs.ub(1); ++_i52)
      rath_defs(_i52).pyield1 = rath_defs_new((_i52 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).pyield1;
    for (int _i53 = rath_defs.lb(1); _i53 <= rath_defs.ub(1); ++_i53)
      rath_defs(_i53).pyield2 = rath_defs_new((_i53 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).pyield2;
    for (int _i54 = rath_defs.lb(1); _i54 <= rath_defs.ub(1); ++_i54)
      rath_defs(_i54).pyield3 = rath_defs_new((_i54 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).pyield3;
    for (int _i55 = rath_defs.lb(1); _i55 <= rath_defs.ub(1); ++_i55)
      rath_defs(_i55).pyield4 = rath_defs_new((_i55 - (rath_defs.lb(1)) + (rath_defs_new.lb(1)))).pyield4;
    for (int _i58 = depvel_defs.lb(3); _i58 <= depvel_defs.ub(3); ++_i58)
      for (int _i57 = depvel_defs.lb(2); _i57 <= depvel_defs.ub(2); ++_i57)
        for (int _i56 = depvel_defs.lb(1); _i56 <= depvel_defs.ub(1); ++_i56)
          depvel_defs(_i56, _i57, _i58) = depvel_defs_new((_i56 - (depvel_defs.lb(1)) + (depvel_defs_new.lb(1))), (_i57 - (depvel_defs.lb(2)) + (depvel_defs_new.lb(2))), (_i58 - (depvel_defs.lb(3)) + (depvel_defs_new.lb(3))));
    for (int _i60 = henry_defs.lb(2); _i60 <= henry_defs.ub(2); ++_i60)
      for (int _i59 = henry_defs.lb(1); _i59 <= henry_defs.ub(1); ++_i59)
        henry_defs(_i59, _i60) = henry_defs_new((_i59 - (henry_defs.lb(1)) + (henry_defs_new.lb(1))), (_i60 - (henry_defs.lb(2)) + (henry_defs_new.lb(2))));
    if (ukca_config.l_ukca_offline) {
      ih_o3_const = 1;
      if ((nwet_constant > 0)) {
        if ((!ct_k298.allocated())) ct_k298 = A1<double>(1, nwet_constant);
        if ((!ct_dhr.allocated())) ct_dhr = A1<double>(1, nwet_constant);
        if ((!ct_kd298.allocated())) ct_kd298 = A2<double>(1, nwet_constant, 1, jpeq);
        if ((!ct_ddhr.allocated())) ct_ddhr = A2<double>(1, nwet_constant, 1, jpeq);
      }
    }
  } else {
    throw std::runtime_error("ukca_chem1_init: lines 804-806 not ported (not run in the BOMEX reference)");
  }
  if ((ukca_config.l_ukca_chem_aero && ukca_config.l_ukca_scale_soa_yield_mt)) {
    ukca_scale_soa_yield();
  }
  if (((ukca_config.l_ukca_chem_aero && ukca_config.l_ukca_scale_soa_yield_isop) && (ukca_config.i_ukca_chem_version >= ichem_ver132))) {
    throw std::runtime_error("ukca_chem1_init: lines 816-816 not ported (not run in the BOMEX reference)");
  }
  return;
}

// ukca_scale_soa_yield (ukca_chem1_dat.f90 lines 888-916)
void ukca_scale_soa_yield() {
  using ukca_config_specification_mod::ukca_config;
  using ukca_chem_defs_mod::ratb_defs;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SCALE_SOA_YIELD";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ratb_defs.size();
  for (i = 1; i <= _e1; ++i) {
    if (((fstreq(std::string(ratb_defs(i).react1), std::string("Monoterp  "))) && (fstreq(std::string(ratb_defs(i).prod1), std::string("Sec_Org   "))))) {
      ratb_defs(i).pyield1 = (ratb_defs(i).pyield1 * ukca_config.soa_yield_scaling_mt);
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
