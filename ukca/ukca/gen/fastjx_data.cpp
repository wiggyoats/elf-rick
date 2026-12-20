// fastjx_data (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/fastjx_data.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/fastjx_data.hpp"
#include "physics/ukca/modules/ukca_error_mod.hpp"
#include "physics/ukca/modules/ukca_missing_data_mod.hpp"
#include "physics/ukca/gen/ukca_error_mod.hpp"

namespace lfric::physics::uk {

// fastjx_set_data_from_config (fastjx_data.f90 lines 567-634)
void fastjx_set_data_from_config() {
  using photol_config_specification_mod::photol_config;
  using fastjx_data::w_;
  using fastjx_data::jfacta;
  using fastjx_data::jind;
  using fastjx_data::jlabel;
  using fastjx_data::titlej;
  using fastjx_data::daa;
  using fastjx_data::fl;
  using fastjx_data::paa;
  using fastjx_data::qaa;
  using fastjx_data::qo2;
  using fastjx_data::qo3;
  using fastjx_data::q1d;
  using fastjx_data::qqq;
  using fastjx_data::qrayl;
  using fastjx_data::raa;
  using fastjx_data::saa;
  using fastjx_data::tqq;
  using fastjx_data::waa;
  using fastjx_data::wl;
  using fastjx_data::atau;
  using fastjx_data::atau0;
  using fastjx_data::jtaumx;
  using fastjx_data::naa;
  using fastjx_data::njval;
  using fastjx_data::nw1;
  using fastjx_data::nw2;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_SET_DATA_FROM_CONFIG";
  [[maybe_unused]] int n_species = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  w_ = photol_config.fastjx_numwl;
  njval = photol_config.njval;
  nw1 = photol_config.nw1;
  nw2 = photol_config.nw2;
  for (int _i1 = 1; _i1 <= (18); ++_i1)
    fl(_i1) = photol_config.fl((_i1 - (1) + (photol_config.fl.lb(1))));
  for (int _i3 = 1; _i3 <= 3; ++_i3)
    for (int _i2 = 1; _i2 <= (18); ++_i2)
      q1d(_i2, _i3) = photol_config.q1d((_i2 - (1) + (photol_config.q1d.lb(1))), (_i3 - (1) + (photol_config.q1d.lb(2))));
  for (int _i5 = 1; _i5 <= 3; ++_i5)
    for (int _i4 = 1; _i4 <= (18); ++_i4)
      qo2(_i4, _i5) = photol_config.qo2((_i4 - (1) + (photol_config.qo2.lb(1))), (_i5 - (1) + (photol_config.qo2.lb(2))));
  for (int _i7 = 1; _i7 <= 3; ++_i7)
    for (int _i6 = 1; _i6 <= (18); ++_i6)
      qo3(_i6, _i7) = photol_config.qo3((_i6 - (1) + (photol_config.qo3.lb(1))), (_i7 - (1) + (photol_config.qo3.lb(2))));
  for (int _i10 = 1; _i10 <= (100); ++_i10)
    for (int _i9 = 1; _i9 <= 2; ++_i9)
      for (int _i8 = 1; _i8 <= (18); ++_i8)
        qqq(_i8, _i9, _i10) = photol_config.qqq((_i8 - (1) + (photol_config.qqq.lb(1))), (_i9 - (1) + (photol_config.qqq.lb(2))), (_i10 - (1) + (photol_config.qqq.lb(3))));
  for (int _i11 = 1; _i11 <= ((18) + 1); ++_i11)
    qrayl(_i11) = photol_config.qrayl((_i11 - (1) + (photol_config.qrayl.lb(1))));
  for (int _i13 = 1; _i13 <= (100); ++_i13)
    for (int _i12 = 1; _i12 <= 3; ++_i12)
      tqq(_i12, _i13) = photol_config.tqq((_i12 - (1) + (photol_config.tqq.lb(1))), (_i13 - (1) + (photol_config.tqq.lb(2))));
  for (int _i14 = 1; _i14 <= (18); ++_i14)
    wl(_i14) = photol_config.wl((_i14 - (1) + (photol_config.wl.lb(1))));
  jtaumx = photol_config.jtaumx;
  naa = photol_config.naa;
  atau = photol_config.atau;
  atau0 = photol_config.atau0;
  for (int _i15 = 1; _i15 <= (40); ++_i15)
    daa(_i15) = photol_config.daa((_i15 - (1) + (photol_config.daa.lb(1))));
  for (int _i18 = 1; _i18 <= (40); ++_i18)
    for (int _i17 = 1; _i17 <= (5); ++_i17)
      for (int _i16 = 1; _i16 <= (8); ++_i16)
        paa(_i16, _i17, _i18) = photol_config.paa((_i16 - (1) + (photol_config.paa.lb(1))), (_i17 - (1) + (photol_config.paa.lb(2))), (_i18 - (1) + (photol_config.paa.lb(3))));
  for (int _i20 = 1; _i20 <= (40); ++_i20)
    for (int _i19 = 1; _i19 <= (5); ++_i19)
      qaa(_i19, _i20) = photol_config.qaa((_i19 - (1) + (photol_config.qaa.lb(1))), (_i20 - (1) + (photol_config.qaa.lb(2))));
  for (int _i21 = 1; _i21 <= (40); ++_i21)
    raa(_i21) = photol_config.raa((_i21 - (1) + (photol_config.raa.lb(1))));
  for (int _i23 = 1; _i23 <= (40); ++_i23)
    for (int _i22 = 1; _i22 <= (5); ++_i22)
      saa(_i22, _i23) = photol_config.saa((_i22 - (1) + (photol_config.saa.lb(1))), (_i23 - (1) + (photol_config.saa.lb(2))));
  for (int _i25 = 1; _i25 <= (40); ++_i25)
    for (int _i24 = 1; _i24 <= (5); ++_i24)
      waa(_i24, _i25) = photol_config.waa((_i24 - (1) + (photol_config.waa.lb(1))), (_i25 - (1) + (photol_config.waa.lb(2))));
  if ((photol_config.i_solcylc_type > 0)) {
    throw std::runtime_error("fastjx_set_data_from_config: lines 612-617 not ported (not run in the BOMEX reference)");
  }
  for (int _i26 = 1; _i26 <= (100); ++_i26)
    titlej(_i26) = photol_config.titlej((_i26 - (1) + (photol_config.titlej.lb(1))));
  n_species = photol_config.jfacta.size();
  if ((!jfacta.allocated())) jfacta = A1<double>(1, n_species);
  for (int _i27 = jfacta.lb(1); _i27 <= jfacta.ub(1); ++_i27)
    jfacta(_i27) = photol_config.jfacta((_i27 - (jfacta.lb(1)) + (photol_config.jfacta.lb(1))));
  if ((!jlabel.allocated())) jlabel = A1<std::string>(1, n_species);
  for (int _i28 = jlabel.lb(1); _i28 <= jlabel.ub(1); ++_i28)
    jlabel(_i28) = photol_config.jlabel((_i28 - (jlabel.lb(1)) + (photol_config.jlabel.lb(1))));
  if ((!jind.allocated())) jind = A1<int>(1, n_species);
  for (int _i29 = jind.lb(1); _i29 <= jind.ub(1); ++_i29)
    jind(_i29) = photol_config.jind((_i29 - (jind.lb(1)) + (photol_config.jind.lb(1))));
  return;
}

// fastjx_set_limits (fastjx_data.f90 lines 312-423)
void fastjx_set_limits(int* error_code_ptr, int row_length, int rows, int model_levels, int n_phot, int* chemlev_p, std::string* error_message_p, std::string* error_routine_p) {
  using ukca_error_mod::errcode_value_unknown;
  using ukca_missing_data_mod::imdi;
  using photol_config_specification_mod::photol_config;
  using fastjx_data::blocking_mode;
  using fastjx_data::lpar;
  using fastjx_data::jpcl;
  using fastjx_data::kpcx;
  using fastjx_data::jjpnl;
  using fastjx_data::jppj;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_SET_LIMITS";
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  (*error_code_ptr) = 0;
  cmessage = "";
  if ((error_message_p != nullptr)) (*error_message_p) = "";
  if ((error_routine_p != nullptr)) (*error_routine_p) = "";
  lpar = model_levels;
  jppj = n_phot;
  if ((chemlev_p != nullptr)) {
    jpcl = (*chemlev_p);
  } else {
    jpcl = model_levels;
  }
  { const auto _c1 = blocking_mode;
  if (_c1 == 0) {
    kpcx = 1;
    jjpnl = (jpcl * kpcx);
  }
  else if (_c1 == 1) {
    kpcx = row_length;
    jjpnl = (jpcl * kpcx);
  }
  else if (_c1 == 2) {
    kpcx = (row_length * rows);
    jjpnl = (jpcl * kpcx);
  }
  else if (_c1 == 3) {
    throw std::runtime_error("fastjx_set_limits: lines 391-394 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == 4) {
    throw std::runtime_error("fastjx_set_limits: lines 400-403 not ported (not run in the BOMEX reference)");
  }
  else if (_c1 == imdi) {
    throw std::runtime_error("fastjx_set_limits: lines 407-410 not ported (not run in the BOMEX reference)");
  }
  else {
    (*error_code_ptr) = errcode_value_unknown;
    error_report(photol_config.i_error_method, error_code_ptr, std::string(cmessage), std::string(routinename), &(*error_message_p), &(*error_routine_p));
  }
  }
  return;
}

// fastjx_allocate_memory (fastjx_data.f90 lines 428-508)
void fastjx_allocate_memory(int row_length, int rows) {
  using fastjx_data::lpar;
  using fastjx_data::kpcx;
  using fastjx_data::sw_band_aer;
  using fastjx_data::nsl;
  using fastjx_data::amf2;
  using fastjx_data::od_block;
  using fastjx_data::od600;
  using fastjx_data::dm_3d;
  using fastjx_data::dm_block;
  using fastjx_data::o3_3d;
  using fastjx_data::o3_block;
  using fastjx_data::odw_3d;
  using fastjx_data::odi_3d;
  using fastjx_data::odw_block;
  using fastjx_data::odi_block;
  using fastjx_data::ods_3d;
  using fastjx_data::ods_block;
  using fastjx_data::pz_all;
  using fastjx_data::pz_block;
  using fastjx_data::pz_3d;
  using fastjx_data::rz_3d;
  using fastjx_data::rz_all;
  using fastjx_data::rz_block;
  using fastjx_data::re_all;
  using fastjx_data::sa_2d;
  using fastjx_data::sa_block;
  using fastjx_data::sza;
  using fastjx_data::szafac;
  using fastjx_data::sza_2d;
  using fastjx_data::szafac_2d;
  using fastjx_data::u0;
  using fastjx_data::tz_3d;
  using fastjx_data::tz_block;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_ALLOCATE_MEMORY";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!amf2.allocated())) amf2 = A3<double>(1, (((2 * ((lpar + 1))) + 1)), 1, (((2 * ((lpar + 1))) + 1)), 1, kpcx);
  if ((!dm_3d.allocated())) dm_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!dm_block.allocated())) dm_block = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!o3_3d.allocated())) o3_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!o3_block.allocated())) o3_block = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!nsl.allocated())) nsl = A2<int>(1, 2, 1, kpcx);
  if ((!odw_3d.allocated())) odw_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!odi_3d.allocated())) odi_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!odw_block.allocated())) odw_block = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!odi_block.allocated())) odi_block = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!ods_3d.allocated())) ods_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!ods_block.allocated())) ods_block = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!od_block.allocated())) od_block = A3<double>(1, kpcx, 1, sw_band_aer, 1, ((lpar + 1)));
  if ((!od600.allocated())) od600 = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!pz_all.allocated())) pz_all = A3<double>(1, row_length, 1, rows, 1, ((lpar + 2)));
  if ((!pz_block.allocated())) pz_block = A2<double>(1, kpcx, 1, ((lpar + 2)));
  if ((!pz_3d.allocated())) pz_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!re_all.allocated())) re_all = A3<double>(1, row_length, 1, rows, 1, ((lpar + 2)));
  if ((!rz_all.allocated())) rz_all = A3<double>(1, row_length, 1, rows, 1, ((lpar + 2)));
  if ((!rz_block.allocated())) rz_block = A2<double>(1, kpcx, 1, ((lpar + 2)));
  if ((!rz_3d.allocated())) rz_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!sa_2d.allocated())) sa_2d = A2<double>(1, row_length, 1, rows);
  if ((!sa_block.allocated())) sa_block = A1<double>(1, kpcx);
  if ((!sza.allocated())) sza = A1<double>(1, kpcx);
  if ((!szafac.allocated())) szafac = A1<double>(1, kpcx);
  if ((!sza_2d.allocated())) sza_2d = A2<double>(1, row_length, 1, rows);
  if ((!szafac_2d.allocated())) szafac_2d = A2<double>(1, row_length, 1, rows);
  if ((!tz_3d.allocated())) tz_3d = A3<double>(1, row_length, 1, rows, 1, ((lpar + 1)));
  if ((!tz_block.allocated())) tz_block = A2<double>(1, kpcx, 1, ((lpar + 1)));
  if ((!u0.allocated())) u0 = A1<double>(1, kpcx);
  return;
}

// fastjx_deallocate_memory (fastjx_data.f90 lines 514-561)
void fastjx_deallocate_memory() {
  using fastjx_data::nsl;
  using fastjx_data::amf2;
  using fastjx_data::od_3d;
  using fastjx_data::od_block;
  using fastjx_data::od600;
  using fastjx_data::dm_3d;
  using fastjx_data::dm_block;
  using fastjx_data::o3_3d;
  using fastjx_data::o3_block;
  using fastjx_data::od;
  using fastjx_data::odw_3d;
  using fastjx_data::odi_3d;
  using fastjx_data::odw_block;
  using fastjx_data::odi_block;
  using fastjx_data::ods_3d;
  using fastjx_data::ods_block;
  using fastjx_data::pz_all;
  using fastjx_data::pz_block;
  using fastjx_data::pz_3d;
  using fastjx_data::rz_3d;
  using fastjx_data::rz_all;
  using fastjx_data::rz_block;
  using fastjx_data::re_all;
  using fastjx_data::sa_2d;
  using fastjx_data::sa_block;
  using fastjx_data::sza;
  using fastjx_data::szafac;
  using fastjx_data::sza_2d;
  using fastjx_data::szafac_2d;
  using fastjx_data::u0;
  using fastjx_data::tz_3d;
  using fastjx_data::tz_block;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FASTJX_DEALLOCATE_MEMORY";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (amf2.allocated()) amf2 = decltype(amf2)();
  if (dm_3d.allocated()) dm_3d = decltype(dm_3d)();
  if (dm_block.allocated()) dm_block = decltype(dm_block)();
  if (o3_3d.allocated()) o3_3d = decltype(o3_3d)();
  if (o3_block.allocated()) o3_block = decltype(o3_block)();
  if (nsl.allocated()) nsl = decltype(nsl)();
  if (od.allocated()) od = decltype(od)();
  if (od600.allocated()) od600 = decltype(od600)();
  if (od_3d.allocated()) od_3d = decltype(od_3d)();
  if (od_block.allocated()) od_block = decltype(od_block)();
  if (odi_3d.allocated()) odi_3d = decltype(odi_3d)();
  if (ods_block.allocated()) ods_block = decltype(ods_block)();
  if (ods_3d.allocated()) ods_3d = decltype(ods_3d)();
  if (odw_3d.allocated()) odw_3d = decltype(odw_3d)();
  if (odi_block.allocated()) odi_block = decltype(odi_block)();
  if (odw_block.allocated()) odw_block = decltype(odw_block)();
  if (pz_all.allocated()) pz_all = decltype(pz_all)();
  if (pz_block.allocated()) pz_block = decltype(pz_block)();
  if (pz_3d.allocated()) pz_3d = decltype(pz_3d)();
  if (re_all.allocated()) re_all = decltype(re_all)();
  if (rz_all.allocated()) rz_all = decltype(rz_all)();
  if (rz_block.allocated()) rz_block = decltype(rz_block)();
  if (rz_3d.allocated()) rz_3d = decltype(rz_3d)();
  if (sa_2d.allocated()) sa_2d = decltype(sa_2d)();
  if (sa_block.allocated()) sa_block = decltype(sa_block)();
  if (sza.allocated()) sza = decltype(sza)();
  if (szafac.allocated()) szafac = decltype(szafac)();
  if (sza_2d.allocated()) sza_2d = decltype(sza_2d)();
  if (szafac_2d.allocated()) szafac_2d = decltype(szafac_2d)();
  if (u0.allocated()) u0 = decltype(u0)();
  if (tz_3d.allocated()) tz_3d = decltype(tz_3d)();
  if (tz_block.allocated()) tz_block = decltype(tz_block)();
  return;
}

// flint (fastjx_data.f90 lines 639-675)
double flint(double tint, double t1, double t2, double t3, double f1, double f2, double f3) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FLINT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  double flint = uninit_value<double>();
  if ((tint <= t2)) {
    if ((tint <= t1)) {
      flint = f1;
    } else {
      flint = (f1 + ((((f2 - f1)) * ((tint - t1))) / ((t2 - t1))));
    }
  } else {
    if ((tint >= t3)) {
      flint = f3;
    } else {
      flint = (f2 + ((((f3 - f2)) * ((tint - t2))) / ((t3 - t2))));
    }
  }
  return flint;
  return flint;
}

}  // namespace lfric::physics::uk
