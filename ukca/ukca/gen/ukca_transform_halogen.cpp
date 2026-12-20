// ukca_transform_halogen (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_transform_halogen.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_transform_halogen_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_transform_halogen (ukca_transform_halogen.f90 lines 132-225)
void ukca_transform_halogen(int rows, int row_length, int model_levels, int tr_ukca, lg forward, double* tracers_p) {
  using ukca_constants::c_hcl;
  using ukca_constants::c_bro;
  using ukca_constants::c_no2;
  using ukca_transform_halogen_mod::n_hcl;
  using ukca_transform_halogen_mod::n_bro;
  using ukca_transform_halogen_mod::n_no2;
  using ukca_transform_halogen_mod::n_cl_tracers;
  using ukca_transform_halogen_mod::n_br_tracers;
  using ukca_transform_halogen_mod::n_n_tracers;
  using ukca_transform_halogen_mod::cl_tracers;
  using ukca_transform_halogen_mod::br_tracers;
  using ukca_transform_halogen_mod::n_tracers;
  using ukca_transform_halogen_mod::s_cl_tracers;
  using ukca_transform_halogen_mod::s_br_tracers;
  using ukca_transform_halogen_mod::s_n_tracers;
  using ukca_transform_halogen_mod::c_cl_tracers;
  using ukca_transform_halogen_mod::c_br_tracers;
  using ukca_transform_halogen_mod::c_n_tracers;
  V4<double> tracers{tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (tr_ukca)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_TRANSFORM_HALOGEN";
  static lg first = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first) {
    ukca_setup_lumping();
    first = false;
  }
  if (forward) {
    transform(row_length, rows, model_levels, tr_ukca, n_n_tracers, ptr(n_tracers), ptr(c_n_tracers), ptr(s_n_tracers), n_no2, c_no2, forward, ptr(tracers));
    transform(row_length, rows, model_levels, tr_ukca, n_cl_tracers, ptr(cl_tracers), ptr(c_cl_tracers), ptr(s_cl_tracers), n_hcl, c_hcl, forward, ptr(tracers));
    transform(row_length, rows, model_levels, tr_ukca, n_br_tracers, ptr(br_tracers), ptr(c_br_tracers), ptr(s_br_tracers), n_bro, c_bro, forward, ptr(tracers));
  } else {
    transform(row_length, rows, model_levels, tr_ukca, n_br_tracers, ptr(br_tracers), ptr(c_br_tracers), ptr(s_br_tracers), n_bro, c_bro, forward, ptr(tracers));
    transform(row_length, rows, model_levels, tr_ukca, n_cl_tracers, ptr(cl_tracers), ptr(c_cl_tracers), ptr(s_cl_tracers), n_hcl, c_hcl, forward, ptr(tracers));
    transform(row_length, rows, model_levels, tr_ukca, n_n_tracers, ptr(n_tracers), ptr(c_n_tracers), ptr(s_n_tracers), n_no2, c_no2, forward, ptr(tracers));
  }
  return;
}

// ukca_setup_lumping (ukca_transform_halogen.f90 lines 509-761)
void ukca_setup_lumping() {
  using asad_mod::advt;
  using asad_mod::jpctr;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  using ukca_constants::c_cl;
  using ukca_constants::c_clo;
  using ukca_constants::c_cl2o2;
  using ukca_constants::c_hocl;
  using ukca_constants::c_oclo;
  using ukca_constants::c_clono2;
  using ukca_constants::c_cfcl3;
  using ukca_constants::c_cf2cl2;
  using ukca_constants::c_mecl;
  using ukca_constants::c_ccl4;
  using ukca_constants::c_cf2clcfcl2;
  using ukca_constants::c_chf2cl;
  using ukca_constants::c_hbr;
  using ukca_constants::c_meccl3;
  using ukca_constants::c_brcl;
  using ukca_constants::c_br;
  using ukca_constants::c_hobr;
  using ukca_constants::c_brono2;
  using ukca_constants::c_mebr;
  using ukca_constants::c_cf3br;
  using ukca_constants::c_ch2br2;
  using ukca_constants::c_n;
  using ukca_constants::c_no;
  using ukca_constants::c_no3;
  using ukca_constants::c_n2o5;
  using ukca_constants::c_ho2no2;
  using ukca_constants::c_hono2;
  using ukca_constants::c_hono;
  using ukca_constants::c_meono2;
  using ukca_constants::c_pan;
  using ukca_constants::c_ppan;
  using ukca_constants::c_ison;
  using ukca_constants::c_mpan;
  using ukca_transform_halogen_mod::source_gas;
  using ukca_transform_halogen_mod::mixed_compound;
  using ukca_transform_halogen_mod::n_hcl;
  using ukca_transform_halogen_mod::n_bro;
  using ukca_transform_halogen_mod::n_no2;
  using ukca_transform_halogen_mod::n_cl_tracers;
  using ukca_transform_halogen_mod::n_br_tracers;
  using ukca_transform_halogen_mod::n_n_tracers;
  using ukca_transform_halogen_mod::cl_tracers;
  using ukca_transform_halogen_mod::br_tracers;
  using ukca_transform_halogen_mod::n_tracers;
  using ukca_transform_halogen_mod::s_cl_tracers;
  using ukca_transform_halogen_mod::s_br_tracers;
  using ukca_transform_halogen_mod::s_n_tracers;
  using ukca_transform_halogen_mod::c_cl_tracers;
  using ukca_transform_halogen_mod::c_br_tracers;
  using ukca_transform_halogen_mod::c_n_tracers;
  using ukca_transform_halogen_mod::modulename;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SETUP_LUMPING";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = jpctr;
  for (i = 1; i <= _e1; ++i) {
    { const auto _c2 = advt(i);
    if (fstreq(std::string(_c2), std::string("HCl       "))) {
      n_hcl = i;
    }
    else if (fstreq(std::string(_c2), std::string("Cl        "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_cl;
      cl_tracers(n_cl_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("ClO       ")) || fstreq(std::string(_c2), std::string("Clx       "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_clo;
      cl_tracers(n_cl_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("Cl2O2     "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = (c_cl2o2 / 2.0);
      cl_tracers(n_cl_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("HOCl      "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_hocl;
      cl_tracers(n_cl_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("OClO      "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_oclo;
      cl_tracers(n_cl_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("ClONO2    "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_clono2;
      cl_tracers(n_cl_tracers) = i;
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_clono2;
      n_tracers(n_n_tracers) = i;
      s_n_tracers(n_n_tracers) = mixed_compound;
    }
    else if (fstreq(std::string(_c2), std::string("CFCl3     "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = (c_cfcl3 / 3.0);
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("CF2Cl2    "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = (c_cf2cl2 / 2.0);
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("MeCl      "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_mecl;
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("CCl4      "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = (c_ccl4 / 4.0);
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("CF2ClCFCl2"))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = (c_cf2clcfcl2 / 3.0);
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("CHF2Cl    "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_chf2cl;
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("MeCCl3    "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = (c_meccl3 / 3.0);
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("BrCl      "))) {
      n_cl_tracers = (n_cl_tracers + 1);
      c_cl_tracers(n_cl_tracers) = c_brcl;
      cl_tracers(n_cl_tracers) = i;
      s_cl_tracers(n_cl_tracers) = mixed_compound;
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_brcl;
      br_tracers(n_br_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("CF2ClBr   "))) {
      throw std::runtime_error("ukca_setup_lumping: lines 644-651 not ported (not run in the BOMEX reference)");
    }
    else if (fstreq(std::string(_c2), std::string("BrO       ")) || fstreq(std::string(_c2), std::string("Brx       "))) {
      n_bro = i;
    }
    else if (fstreq(std::string(_c2), std::string("Br        "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_br;
      br_tracers(n_br_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("HBr       "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_hbr;
      br_tracers(n_br_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("HOBr      "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_hobr;
      br_tracers(n_br_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("BrONO2    "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_brono2;
      br_tracers(n_br_tracers) = i;
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_brono2;
      n_tracers(n_n_tracers) = i;
      s_n_tracers(n_n_tracers) = mixed_compound;
    }
    else if (fstreq(std::string(_c2), std::string("MeBr      "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_mebr;
      br_tracers(n_br_tracers) = i;
      s_br_tracers(n_br_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("CF3Br     "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = c_cf3br;
      br_tracers(n_br_tracers) = i;
      s_br_tracers(n_br_tracers) = source_gas;
    }
    else if (fstreq(std::string(_c2), std::string("CH2Br2    "))) {
      n_br_tracers = (n_br_tracers + 1);
      c_br_tracers(n_br_tracers) = (c_ch2br2 / 2.0);
      br_tracers(n_br_tracers) = i;
      s_br_tracers(n_br_tracers) = 1;
    }
    else if (fstreq(std::string(_c2), std::string("N         "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_n;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("NO        "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_no;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("NO2       ")) || fstreq(std::string(_c2), std::string("NOx       "))) {
      n_no2 = i;
    }
    else if (fstreq(std::string(_c2), std::string("NO3       "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_no3;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("N2O5      "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = (c_n2o5 / 2.0);
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("HO2NO2    "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_ho2no2;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("HONO2     "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_hono2;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("HONO      "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_hono;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("MeONO2    "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_meono2;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("PAN       "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_pan;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("PPAN      "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_ppan;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("ISON      "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_ison;
      n_tracers(n_n_tracers) = i;
    }
    else if (fstreq(std::string(_c2), std::string("MPAN      "))) {
      n_n_tracers = (n_n_tracers + 1);
      c_n_tracers(n_n_tracers) = c_mpan;
      n_tracers(n_n_tracers) = i;
    }
    else {
      ummessage = (std::string((std::string("Species: ") + std::string(advt(i)))) + std::string(" not included in CASE"));
      if ((printstatus > prstatus_oper)) umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string((std::string((std::string(modulename) + std::string(":"))) + std::string(routinename)))), nullptr, nullptr, nullptr, nullptr);
    }
    }
  } }
}

// transform (ukca_transform_halogen.f90 lines 228-507)
void transform(int row_length, int rows, int model_levels, int tr_ukca, int n_tracers, int* iposition_p, double* c_tracers_p, int* s_tracers_p, int major, double c_major, lg forward, double* tracers_p) {
  using ukca_transform_halogen_mod::unrestricted;
  using ukca_transform_halogen_mod::source_gas;
  using ukca_transform_halogen_mod::mixed_compound;
  V1<int> iposition{iposition_p, 1};
  V1<double> c_tracers{c_tracers_p, 1};
  V1<int> s_tracers{s_tracers_p, 1};
  V4<double> tracers{tracers_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (tr_ukca)};
  const double rafeps = 1e-150;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "TRANSFORM";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] A3<double> total_all;
  [[maybe_unused]] A3<double> total_source;
  [[maybe_unused]] A3<double> total_nochange;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  total_all = A3<double>(1, row_length, 1, rows, 1, model_levels);
  total_source = A3<double>(1, row_length, 1, rows, 1, model_levels);
  total_nochange = A3<double>(1, row_length, 1, rows, 1, model_levels);
  for (int _i3 = total_all.lb(3); _i3 <= total_all.ub(3); ++_i3)
    for (int _i2 = total_all.lb(2); _i2 <= total_all.ub(2); ++_i2)
      for (int _i1 = total_all.lb(1); _i1 <= total_all.ub(1); ++_i1)
        total_all(_i1, _i2, _i3) = 0.0;
  for (int _i6 = total_source.lb(3); _i6 <= total_source.ub(3); ++_i6)
    for (int _i5 = total_source.lb(2); _i5 <= total_source.ub(2); ++_i5)
      for (int _i4 = total_source.lb(1); _i4 <= total_source.ub(1); ++_i4)
        total_source(_i4, _i5, _i6) = 0.0;
  for (int _i9 = total_nochange.lb(3); _i9 <= total_nochange.ub(3); ++_i9)
    for (int _i8 = total_nochange.lb(2); _i8 <= total_nochange.ub(2); ++_i8)
      for (int _i7 = total_nochange.lb(1); _i7 <= total_nochange.ub(1); ++_i7)
        total_nochange(_i7, _i8, _i9) = 0.0;
  { const int _e10 = n_tracers;
  for (i = 1; i <= _e10; ++i) {
    { const auto _c11 = s_tracers(i);
    if (_c11 == unrestricted) {
      for (int _i14 = total_all.lb(3); _i14 <= total_all.ub(3); ++_i14)
        for (int _i13 = total_all.lb(2); _i13 <= total_all.ub(2); ++_i13)
          for (int _i12 = total_all.lb(1); _i12 <= total_all.ub(1); ++_i12)
            total_all(_i12, _i13, _i14) = (total_all(_i12, _i13, _i14) + (tracers((_i12 - (total_all.lb(1)) + (1)), (_i13 - (total_all.lb(2)) + (1)), (_i14 - (total_all.lb(3)) + (1)), iposition(i)) / c_tracers(i)));
    }
    else if (_c11 == source_gas) {
      for (int _i17 = total_source.lb(3); _i17 <= total_source.ub(3); ++_i17)
        for (int _i16 = total_source.lb(2); _i16 <= total_source.ub(2); ++_i16)
          for (int _i15 = total_source.lb(1); _i15 <= total_source.ub(1); ++_i15)
            total_source(_i15, _i16, _i17) = (total_source(_i15, _i16, _i17) + (tracers((_i15 - (total_source.lb(1)) + (1)), (_i16 - (total_source.lb(2)) + (1)), (_i17 - (total_source.lb(3)) + (1)), iposition(i)) / c_tracers(i)));
    }
    else if (_c11 == mixed_compound) {
      for (int _i20 = total_nochange.lb(3); _i20 <= total_nochange.ub(3); ++_i20)
        for (int _i19 = total_nochange.lb(2); _i19 <= total_nochange.ub(2); ++_i19)
          for (int _i18 = total_nochange.lb(1); _i18 <= total_nochange.ub(1); ++_i18)
            total_nochange(_i18, _i19, _i20) = (total_nochange(_i18, _i19, _i20) + (tracers((_i18 - (total_nochange.lb(1)) + (1)), (_i19 - (total_nochange.lb(2)) + (1)), (_i20 - (total_nochange.lb(3)) + (1)), iposition(i)) / c_tracers(i)));
    }
    }
  } }
  if (forward) {
    for (int _i23 = 1; _i23 <= model_levels; ++_i23)
      for (int _i22 = 1; _i22 <= rows; ++_i22)
        for (int _i21 = 1; _i21 <= row_length; ++_i21)
          tracers(_i21, _i22, _i23, major) = (tracers(_i21, _i22, _i23, major) - (c_major * total_nochange((_i21 - (1) + (total_nochange.lb(1))), (_i22 - (1) + (total_nochange.lb(2))), (_i23 - (1) + (total_nochange.lb(3))))));
    { const int _e24 = n_tracers;
    for (i = 1; i <= _e24; ++i) {
      if ((s_tracers(i) < mixed_compound)) {
        std::vector<char> _mask25(std::size_t(((row_length) - (1) + 1) * ((rows) - (1) + 1) * ((model_levels) - (1) + 1)));
        for (int _i28 = 1; _i28 <= model_levels; ++_i28)
          for (int _i27 = 1; _i27 <= rows; ++_i27)
            for (int _i26 = 1; _i26 <= row_length; ++_i26)
              _mask25[std::size_t((_i26 - (1)) + (_i27 - (1)) * ((row_length) - (1) + 1) + (_i28 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))] = ((tracers(_i26, _i27, _i28, major) < rafeps));
        for (int _i31 = 1; _i31 <= model_levels; ++_i31)
          for (int _i30 = 1; _i30 <= rows; ++_i30)
            for (int _i29 = 1; _i29 <= row_length; ++_i29)
              if (_mask25[std::size_t((_i29 - (1)) + (_i30 - (1)) * ((row_length) - (1) + 1) + (_i31 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))]) tracers(_i29, _i30, _i31, iposition(i)) = rafeps;
      }
    } }
    std::vector<char> _mask32(std::size_t(((row_length) - (1) + 1) * ((rows) - (1) + 1) * ((model_levels) - (1) + 1)));
    for (int _i35 = 1; _i35 <= model_levels; ++_i35)
      for (int _i34 = 1; _i34 <= rows; ++_i34)
        for (int _i33 = 1; _i33 <= row_length; ++_i33)
          _mask32[std::size_t((_i33 - (1)) + (_i34 - (1)) * ((row_length) - (1) + 1) + (_i35 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))] = ((tracers(_i33, _i34, _i35, major) < rafeps));
    for (int _i38 = 1; _i38 <= model_levels; ++_i38)
      for (int _i37 = 1; _i37 <= rows; ++_i37)
        for (int _i36 = 1; _i36 <= row_length; ++_i36)
          if (_mask32[std::size_t((_i36 - (1)) + (_i37 - (1)) * ((row_length) - (1) + 1) + (_i38 - (1)) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))]) tracers(_i36, _i37, _i38, major) = rafeps;
    for (int _i41 = total_source.lb(3); _i41 <= total_source.ub(3); ++_i41)
      for (int _i40 = total_source.lb(2); _i40 <= total_source.ub(2); ++_i40)
        for (int _i39 = total_source.lb(1); _i39 <= total_source.ub(1); ++_i39)
          if (_mask32[std::size_t((_i39 - (total_source.lb(1))) + (_i40 - (total_source.lb(2))) * ((row_length) - (1) + 1) + (_i41 - (total_source.lb(3))) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))]) total_source(_i39, _i40, _i41) = rafeps;
    for (int _i44 = total_all.lb(3); _i44 <= total_all.ub(3); ++_i44)
      for (int _i43 = total_all.lb(2); _i43 <= total_all.ub(2); ++_i43)
        for (int _i42 = total_all.lb(1); _i42 <= total_all.ub(1); ++_i42)
          if (_mask32[std::size_t((_i42 - (total_all.lb(1))) + (_i43 - (total_all.lb(2))) * ((row_length) - (1) + 1) + (_i44 - (total_all.lb(3))) * ((row_length) - (1) + 1) * ((rows) - (1) + 1))]) total_all(_i42, _i43, _i44) = rafeps;
    for (int _i47 = total_nochange.lb(3); _i47 <= total_nochange.ub(3); ++_i47)
      for (int _i46 = total_nochange.lb(2); _i46 <= total_nochange.ub(2); ++_i46)
        for (int _i45 = total_nochange.lb(1); _i45 <= total_nochange.ub(1); ++_i45)
          total_nochange(_i45, _i46, _i47) = ((total_source((_i45 - (total_nochange.lb(1)) + (total_source.lb(1))), (_i46 - (total_nochange.lb(2)) + (total_source.lb(2))), (_i47 - (total_nochange.lb(3)) + (total_source.lb(3)))) * c_major) / fmax2(tracers((_i45 - (total_nochange.lb(1)) + (1)), (_i46 - (total_nochange.lb(2)) + (1)), (_i47 - (total_nochange.lb(3)) + (1)), major), rafeps));
    { const int _e48 = n_tracers;
    for (i = 1; i <= _e48; ++i) {
      { const auto _c49 = s_tracers(i);
      if (_c49 == unrestricted) {
        for (int _i52 = 1; _i52 <= model_levels; ++_i52)
          for (int _i51 = 1; _i51 <= rows; ++_i51)
            for (int _i50 = 1; _i50 <= row_length; ++_i50)
              if (((total_nochange((_i50 - (1) + (total_nochange.lb(1))), (_i51 - (1) + (total_nochange.lb(2))), (_i52 - (1) + (total_nochange.lb(3)))) > 1.0))) tracers(_i50, _i51, _i52, iposition(i)) = rafeps;
      }
      else if (_c49 == source_gas) {
        for (int _i55 = 1; _i55 <= model_levels; ++_i55)
          for (int _i54 = 1; _i54 <= rows; ++_i54)
            for (int _i53 = 1; _i53 <= row_length; ++_i53)
              if (((total_nochange((_i53 - (1) + (total_nochange.lb(1))), (_i54 - (1) + (total_nochange.lb(2))), (_i55 - (1) + (total_nochange.lb(3)))) > 1.0))) tracers(_i53, _i54, _i55, iposition(i)) = (tracers(_i53, _i54, _i55, iposition(i)) / total_nochange((_i53 - (1) + (total_nochange.lb(1))), (_i54 - (1) + (total_nochange.lb(2))), (_i55 - (1) + (total_nochange.lb(3)))));
      }
      }
    } }
    for (int _i58 = total_all.lb(3); _i58 <= total_all.ub(3); ++_i58)
      for (int _i57 = total_all.lb(2); _i57 <= total_all.ub(2); ++_i57)
        for (int _i56 = total_all.lb(1); _i56 <= total_all.ub(1); ++_i56)
          if (((total_nochange((_i56 - (total_all.lb(1)) + (total_nochange.lb(1))), (_i57 - (total_all.lb(2)) + (total_nochange.lb(2))), (_i58 - (total_all.lb(3)) + (total_nochange.lb(3)))) > 1.0))) total_all(_i56, _i57, _i58) = rafeps;
    for (int _i61 = 1; _i61 <= model_levels; ++_i61)
      for (int _i60 = 1; _i60 <= rows; ++_i60)
        for (int _i59 = 1; _i59 <= row_length; ++_i59)
          tracers(_i59, _i60, _i61, major) = fmax2((tracers(_i59, _i60, _i61, major) - (c_major * total_source((_i59 - (1) + (total_source.lb(1))), (_i60 - (1) + (total_source.lb(2))), (_i61 - (1) + (total_source.lb(3)))))), rafeps);
    for (int _i64 = total_nochange.lb(3); _i64 <= total_nochange.ub(3); ++_i64)
      for (int _i63 = total_nochange.lb(2); _i63 <= total_nochange.ub(2); ++_i63)
        for (int _i62 = total_nochange.lb(1); _i62 <= total_nochange.ub(1); ++_i62)
          total_nochange(_i62, _i63, _i64) = ((total_all((_i62 - (total_nochange.lb(1)) + (total_all.lb(1))), (_i63 - (total_nochange.lb(2)) + (total_all.lb(2))), (_i64 - (total_nochange.lb(3)) + (total_all.lb(3)))) * c_major) / fmax2(tracers((_i62 - (total_nochange.lb(1)) + (1)), (_i63 - (total_nochange.lb(2)) + (1)), (_i64 - (total_nochange.lb(3)) + (1)), major), rafeps));
    { const int _e65 = n_tracers;
    for (i = 1; i <= _e65; ++i) {
      if ((s_tracers(i) == unrestricted)) {
        for (int _i68 = 1; _i68 <= model_levels; ++_i68)
          for (int _i67 = 1; _i67 <= rows; ++_i67)
            for (int _i66 = 1; _i66 <= row_length; ++_i66)
              if (((total_nochange((_i66 - (1) + (total_nochange.lb(1))), (_i67 - (1) + (total_nochange.lb(2))), (_i68 - (1) + (total_nochange.lb(3)))) > 1.0))) tracers(_i66, _i67, _i68, iposition(i)) = (tracers(_i66, _i67, _i68, iposition(i)) / total_nochange((_i66 - (1) + (total_nochange.lb(1))), (_i67 - (1) + (total_nochange.lb(2))), (_i68 - (1) + (total_nochange.lb(3)))));
      }
    } }
    for (int _i71 = 1; _i71 <= model_levels; ++_i71)
      for (int _i70 = 1; _i70 <= rows; ++_i70)
        for (int _i69 = 1; _i69 <= row_length; ++_i69)
          tracers(_i69, _i70, _i71, major) = fmax2((tracers(_i69, _i70, _i71, major) - (c_major * total_all((_i69 - (1) + (total_all.lb(1))), (_i70 - (1) + (total_all.lb(2))), (_i71 - (1) + (total_all.lb(3)))))), rafeps);
  } else {
    for (int _i74 = 1; _i74 <= model_levels; ++_i74)
      for (int _i73 = 1; _i73 <= rows; ++_i73)
        for (int _i72 = 1; _i72 <= row_length; ++_i72)
          tracers(_i72, _i73, _i74, major) = (tracers(_i72, _i73, _i74, major) + (c_major * (((total_all((_i72 - (1) + (total_all.lb(1))), (_i73 - (1) + (total_all.lb(2))), (_i74 - (1) + (total_all.lb(3)))) + total_source((_i72 - (1) + (total_source.lb(1))), (_i73 - (1) + (total_source.lb(2))), (_i74 - (1) + (total_source.lb(3))))) + total_nochange((_i72 - (1) + (total_nochange.lb(1))), (_i73 - (1) + (total_nochange.lb(2))), (_i74 - (1) + (total_nochange.lb(3))))))));
  }
  total_all = decltype(total_all)();
  total_source = decltype(total_source)();
  total_nochange = decltype(total_nochange)();
  return;
}

}  // namespace lfric::physics::uk
