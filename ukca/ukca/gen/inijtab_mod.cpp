// inijtab_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/inijtab_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_stdto3_mod.hpp"
#include <cstdlib>
#include "physics/ukca/hand/ukca_stdto3_table.hpp"
#include "physics/ukca/modules/ukca_tbjs_mod.hpp"
#include "physics/ukca/modules/ukca_crossec_mod.hpp"
#include "physics/ukca/modules/ukca_parpho_mod.hpp"
#include "physics/ukca/modules/photol_config_specification_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/fill_spectra_mod.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/scatcs_mod.hpp"
#include "physics/ukca/gen/setzen_mod.hpp"
#include "physics/ukca/gen/settab_mod.hpp"
#include "physics/ukca/gen/lymana_mod.hpp"
#include "physics/ukca/gen/acsn2o5_mod.hpp"
#include "physics/ukca/gen/acsn2o_mod.hpp"
#include "physics/ukca/gen/acsccl4_mod.hpp"
#include "physics/ukca/gen/acsf11_mod.hpp"
#include "physics/ukca/gen/acsf12_mod.hpp"
#include "physics/ukca/gen/acsf22_mod.hpp"
#include "physics/ukca/gen/acsmc_mod.hpp"
#include "physics/ukca/gen/quanto12_mod.hpp"
#include "physics/ukca/gen/acso3_mod.hpp"
#include "physics/ukca/gen/acshno3_mod.hpp"
#include "physics/ukca/gen/acscnit_mod.hpp"
#include "physics/ukca/gen/acsh2o2_mod.hpp"
#include "physics/ukca/gen/acsbrcl_mod.hpp"
#include "physics/ukca/gen/acsno2_mod.hpp"
#include "physics/ukca/gen/acscos_mod.hpp"
#include "physics/ukca/gen/acsmena_mod.hpp"
#include "physics/ukca/gen/acsdbrm_mod.hpp"
#include "physics/ukca/gen/acscs2_mod.hpp"
#include "physics/ukca/gen/acsh2so4_mod.hpp"
#include "physics/ukca/gen/acsso3_mod.hpp"
#include "physics/ukca/gen/acsno_mod.hpp"
#include "physics/ukca/gen/acssr_mod.hpp"

namespace lfric::physics::uk {

// inijtab (inijtab_mod.f90 lines 102-579)
void inijtab(int* current_time_p, lg l_ukca_fastjx) {
  using ukca_stdto3_mod::nin;
  using ukca_tbjs_mod::tabj2a;
  using ukca_tbjs_mod::tabj2b;
  using ukca_tbjs_mod::tabj3;
  using ukca_tbjs_mod::tabj3a;
  using ukca_tbjs_mod::tabjno;
  using ukca_tbjs_mod::tabjno31;
  using ukca_tbjs_mod::tabjno32;
  using ukca_tbjs_mod::tabjno2;
  using ukca_tbjs_mod::tabjn2o5;
  using ukca_tbjs_mod::tabjhno3;
  using ukca_tbjs_mod::tabjh2o;
  using ukca_tbjs_mod::tabjh2o2;
  using ukca_tbjs_mod::tabjf11;
  using ukca_tbjs_mod::tabjf12;
  using ukca_tbjs_mod::tabjf22;
  using ukca_tbjs_mod::tabjf113;
  using ukca_tbjs_mod::tabjch3cl;
  using ukca_tbjs_mod::tabjccl4;
  using ukca_tbjs_mod::tabjcnita;
  using ukca_tbjs_mod::tabjcnitb;
  using ukca_tbjs_mod::tabjhcl;
  using ukca_tbjs_mod::tabjhocl;
  using ukca_tbjs_mod::tabjpna;
  using ukca_tbjs_mod::tabjcl2o2;
  using ukca_tbjs_mod::tabjn2o;
  using ukca_tbjs_mod::tabjbrcl;
  using ukca_tbjs_mod::tabjbrno3;
  using ukca_tbjs_mod::tabjhobr;
  using ukca_tbjs_mod::tabjbro;
  using ukca_tbjs_mod::tabjoclo;
  using ukca_tbjs_mod::tabjc2oa;
  using ukca_tbjs_mod::tabjc2ob;
  using ukca_tbjs_mod::tabjmhp;
  using ukca_tbjs_mod::tabjmcfm;
  using ukca_tbjs_mod::tabjch3br;
  using ukca_tbjs_mod::tabjf12b1;
  using ukca_tbjs_mod::tabjf13b1;
  using ukca_tbjs_mod::tabjcof2;
  using ukca_tbjs_mod::tabjcofcl;
  using ukca_tbjs_mod::tabjch4;
  using ukca_tbjs_mod::tabjcos;
  using ukca_tbjs_mod::tabjco2;
  using ukca_tbjs_mod::tabjhono;
  using ukca_tbjs_mod::tabjmena;
  using ukca_tbjs_mod::tabjchbr3;
  using ukca_tbjs_mod::tabjdbrm;
  using ukca_tbjs_mod::tabjcs2;
  using ukca_tbjs_mod::tabjh2so4;
  using ukca_tbjs_mod::tabjso3;
  using ukca_tbjs_mod::tabpres;
  using ukca_tbjs_mod::tabang;
  using ukca_tbjs_mod::tabt;
  using ukca_tbjs_mod::tabo3;
  using ukca_tbjs_mod::sao3c;
  using ukca_crossec_mod::accl4;
  using ukca_crossec_mod::acl2o2;
  using ukca_crossec_mod::amcfm;
  using ukca_crossec_mod::acnita;
  using ukca_crossec_mod::acnitb;
  using ukca_crossec_mod::aco2;
  using ukca_crossec_mod::af11;
  using ukca_crossec_mod::af113;
  using ukca_crossec_mod::af12;
  using ukca_crossec_mod::af22;
  using ukca_crossec_mod::ah2o;
  using ukca_crossec_mod::ah2o2;
  using ukca_crossec_mod::ahcl;
  using ukca_crossec_mod::ahno3;
  using ukca_crossec_mod::ahocl;
  using ukca_crossec_mod::ach3cl;
  using ukca_crossec_mod::an2o;
  using ukca_crossec_mod::an2o5;
  using ukca_crossec_mod::ano;
  using ukca_crossec_mod::ano2;
  using ukca_crossec_mod::ano31;
  using ukca_crossec_mod::ano32;
  using ukca_crossec_mod::ao2;
  using ukca_crossec_mod::ao2a;
  using ukca_crossec_mod::ao2b;
  using ukca_crossec_mod::abrcl;
  using ukca_crossec_mod::abrno3;
  using ukca_crossec_mod::abro;
  using ukca_crossec_mod::ahobr;
  using ukca_crossec_mod::aoclo;
  using ukca_crossec_mod::ac2oa;
  using ukca_crossec_mod::ac2ob;
  using ukca_crossec_mod::amhp;
  using ukca_crossec_mod::ao2sr;
  using ukca_crossec_mod::ao3;
  using ukca_crossec_mod::apna;
  using ukca_crossec_mod::acof2;
  using ukca_crossec_mod::acofcl;
  using ukca_crossec_mod::ach3br;
  using ukca_crossec_mod::af12b1;
  using ukca_crossec_mod::af13b1;
  using ukca_crossec_mod::scs;
  using ukca_crossec_mod::qeno2;
  using ukca_crossec_mod::qeo1d;
  using ukca_crossec_mod::quanta;
  using ukca_crossec_mod::ach4;
  using ukca_crossec_mod::wavenm;
  using ukca_crossec_mod::ahono;
  using ukca_crossec_mod::aocs;
  using ukca_crossec_mod::amena;
  using ukca_crossec_mod::achbr3;
  using ukca_crossec_mod::adbrm;
  using ukca_crossec_mod::acs2;
  using ukca_crossec_mod::ah2so4;
  using ukca_crossec_mod::aso3;
  using ukca_parpho_mod::jplevp1;
  using ukca_parpho_mod::jplev;
  using ukca_parpho_mod::jpchi;
  using ukca_parpho_mod::jpwav;
  using ukca_parpho_mod::jplo;
  using ukca_parpho_mod::jphi;
  using ukca_parpho_mod::jptem;
  using ukca_parpho_mod::jpo3p;
  using photol_config_specification_mod::photol_config;
  const auto& gg = photol_constants_mod::const_g;
  const auto& rgas = photol_constants_mod::const_r;
  using umprintmgr::ummessage;
  V1<int> current_time{current_time_p, 1};
  const lg l_lookup = true;
  const double colfac = 2.132e20;
  const double r2o2 = 0.209;
  const double albedo = 0.30;
  const lg lscat = true;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "INIJTAB";
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jlu = uninit_value<int>();
  [[maybe_unused]] int jll = uninit_value<int>();
  [[maybe_unused]] int jo = uninit_value<int>();
  [[maybe_unused]] int jt = uninit_value<int>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double o3above = uninit_value<double>();
  [[maybe_unused]] double cinf = uninit_value<double>();
  [[maybe_unused]] double csup = uninit_value<double>();
  [[maybe_unused]] double dpdif = uninit_value<double>();
  [[maybe_unused]] double pdif = uninit_value<double>();
  [[maybe_unused]] double qu = uninit_value<double>();
  [[maybe_unused]] A1<double> factor(1, jpwav);
  [[maybe_unused]] A1<double> do2c(1, jplev);
  [[maybe_unused]] A1<double> do3c(1, jplev);
  [[maybe_unused]] A1<double> drsc(1, jplev);
  [[maybe_unused]] A1<double> do3cu(1, jplev);
  [[maybe_unused]] A1<double> pres(1, jplevp1);
  [[maybe_unused]] A1<double> presc(1, jplev);
  [[maybe_unused]] A1<double> o3vmrc(1, jplev);
  [[maybe_unused]] A1<double> sao2(1, jplevp1);
  [[maybe_unused]] A3<double> tabs(1, jplev, 1, jpchi, 1, jpwav);
  [[maybe_unused]] A1<double> tempc(1, jplev);
  [[maybe_unused]] A2<double> tspo2(1, jplev, 1, jpchi);
  [[maybe_unused]] A1<double> zenmax(1, jplev);
  [[maybe_unused]] A1<double> alt(1, jplevp1);
  [[maybe_unused]] A1<double> altc(1, jplev);
  [[maybe_unused]] A1<double> dalt(1, jplev);
  [[maybe_unused]] A1<double> rdtemp(1, nin);
  [[maybe_unused]] A1<double> rdpres(1, nin);
  [[maybe_unused]] A1<double> rdo3v(1, nin);
  [[maybe_unused]] int last_wn = uninit_value<int>();
  [[maybe_unused]] double tau = uninit_value<double>();
  [[maybe_unused]] A1<double> quanta_cyc(1, jpwav);
  [[maybe_unused]] A1<double> quanta_in(1, jpwav);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nin;
  for (l = 1; l <= _e1; ++l) {
    {  // hand: 242, the three reals of the record (strtod is correctly rounded, as the list-directed read)
      char* e_ = nullptr;
      rdpres(l) = std::strtod(ukca_stdto3_mod::stdto3[l - 1], &e_);
      rdtemp(l) = std::strtod(e_, &e_);
      rdo3v(l) = std::strtod(e_, &e_);
    }
  } }
  pres(1) = rdpres(1);
  pres(jplevp1) = rdpres(nin);
  pdif = (std::log(rdpres(1)) - std::log(rdpres(nin)));
  dpdif = (pdif / (static_cast<double>((jplevp1 - 1))));
  { const int _e2 = (jplevp1 - 1);
  for (l = 2; l <= _e2; ++l) {
    pres(l) = std::exp((std::log(pres((l - 1))) - dpdif));
  } }
  { const int _e3 = jplev;
  for (l = 1; l <= _e3; ++l) {
    presc(l) = std::exp((0.5 * ((std::log(pres(l)) + std::log(pres((l + 1)))))));
    tabpres(l) = presc(l);
  } }
  { const int _e4 = jplev;
  for (l = 1; l <= _e4; ++l) {
    { const int _e5 = nin;
    for (jl = 1; jl <= _e5; ++jl) {
      if ((rdpres(jl) < presc(l))) break;
    } }
    jlu = jl;
    jll = (jl - 1);
    csup = (((std::log(rdpres(jll)) - std::log(presc(l)))) / ((std::log(rdpres(jll)) - std::log(rdpres(jlu)))));
    cinf = (1.0 - csup);
    tempc(l) = ((csup * rdtemp(jlu)) + (cinf * rdtemp(jll)));
    o3vmrc(l) = ((csup * rdo3v(jlu)) + (cinf * rdo3v(jll)));
  } }
  pres(1) = 1013.0;
  alt(1) = 0.0;
  { const int _e6 = jplevp1;
  for (l = 2; l <= _e6; ++l) {
    alt(l) = (alt((l - 1)) + ((((0.001 * rgas) * tempc((l - 1))) * std::log((pres((l - 1)) / pres(l)))) / gg));
  } }
  { const int _e7 = jplev;
  for (l = 1; l <= _e7; ++l) {
    altc(l) = (0.5 * ((alt((l + 1)) + alt(l))));
    dalt(l) = (alt((l + 1)) - alt(l));
  } }
  { const int _e8 = jplevp1;
  for (l = 1; l <= _e8; ++l) {
    sao2(l) = (((r2o2 * 100.0) * pres(l)) * colfac);
  } }
  { const int _e9 = jplev;
  for (l = 1; l <= _e9; ++l) {
    do2c(l) = (((sao2(l) - sao2((l + 1)))) / ((1.0e5 * dalt(l))));
    drsc(l) = (do2c(l) / r2o2);
  } }
  do2c(jplev) = (do2c(jplev) + (sao2(jplevp1) / ((1.0e5 * dalt(jplev)))));
  { const int _e10 = jplev;
  for (l = 1; l <= _e10; ++l) {
    do3c(l) = ((o3vmrc(l) * do2c(l)) / r2o2);
  } }
  o3above = (((0.5 * o3vmrc(jplev)) * sao2(jplevp1)) / r2o2);
  do3c(jplev) = (do3c(jplev) + (o3above / ((1.0e5 * dalt(jplev)))));
  sao3c(jplev) = (0.5 * ((o3above + ((1.0e5 * do3c(jplev)) * dalt(jplev)))));
  { const int _e11 = 1; const int _s12 = (-1);
  for (l = (jplev - 1); _s12 > 0 ? l <= _e11 : l >= _e11; l += _s12) {
    sao3c(l) = (sao3c((l + 1)) + (0.5e5 * (((dalt((l + 1)) * do3c((l + 1))) + (dalt(l) * do3c(l))))));
  } }
  fill_spectra();
  if (l_ukca_fastjx) {
    throw std::runtime_error("inijtab: lines 319-321 not ported (not run in the BOMEX reference)");
  } else {
    last_wn = jphi;
  }
  umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("inijtab_mod")), nullptr, nullptr, nullptr, nullptr);
  scatcs(jpwav, ptr(scs), ptr(wavenm));
  setzen(ptr(tabang), ptr(zenmax), ptr(altc), ptr(tabt), ptr(tabo3));
  if ((photol_config.i_solcylc_type > 0)) {
    throw std::runtime_error("inijtab: lines 339-341 not ported (not run in the BOMEX reference)");
  } else {
    for (int _i13 = 1; _i13 <= jpwav; ++_i13)
      quanta_in(_i13) = quanta(_i13);
  }
  { const int _e14 = jpo3p;
  for (jo = 1; jo <= _e14; ++jo) {
    { const int _e15 = jplev;
    for (jl = 1; jl <= _e15; ++jl) {
      do3cu(jl) = (do3c(jl) * tabo3(jo));
    } }
    settab(ptr(alt), ptr(altc), ptr(do2c), ptr(do3cu), ptr(tempc), ptr(drsc), ptr(tabs), ptr(tabang), albedo, lscat, ptr(tspo2), ptr(scs), ptr(ao2), ptr(ao2sr), ptr(ao3), ptr(dalt));
    for (int _i18 = 1; _i18 <= (3); ++_i18)
      for (int _i17 = 1; _i17 <= (20); ++_i17)
        for (int _i16 = 1; _i16 <= (((64) - 1)); ++_i16)
          tabj2a(_i16, _i17, _i18, jo) = 0.0;
    for (int _i21 = 1; _i21 <= (3); ++_i21)
      for (int _i20 = 1; _i20 <= (20); ++_i20)
        for (int _i19 = 1; _i19 <= (((64) - 1)); ++_i19)
          tabj2b(_i19, _i20, _i21, jo) = 0.0;
    for (int _i24 = 1; _i24 <= (3); ++_i24)
      for (int _i23 = 1; _i23 <= (20); ++_i23)
        for (int _i22 = 1; _i22 <= (((64) - 1)); ++_i22)
          tabj3(_i22, _i23, _i24, jo) = 0.0;
    for (int _i27 = 1; _i27 <= (3); ++_i27)
      for (int _i26 = 1; _i26 <= (20); ++_i26)
        for (int _i25 = 1; _i25 <= (((64) - 1)); ++_i25)
          tabj3a(_i25, _i26, _i27, jo) = 0.0;
    for (int _i30 = 1; _i30 <= (3); ++_i30)
      for (int _i29 = 1; _i29 <= (20); ++_i29)
        for (int _i28 = 1; _i28 <= (((64) - 1)); ++_i28)
          tabjno2(_i28, _i29, _i30, jo) = 0.0;
    for (int _i33 = 1; _i33 <= (3); ++_i33)
      for (int _i32 = 1; _i32 <= (20); ++_i32)
        for (int _i31 = 1; _i31 <= (((64) - 1)); ++_i31)
          tabjno(_i31, _i32, _i33, jo) = 0.0;
    for (int _i36 = 1; _i36 <= (3); ++_i36)
      for (int _i35 = 1; _i35 <= (20); ++_i35)
        for (int _i34 = 1; _i34 <= (((64) - 1)); ++_i34)
          tabjno31(_i34, _i35, _i36, jo) = 0.0;
    for (int _i39 = 1; _i39 <= (3); ++_i39)
      for (int _i38 = 1; _i38 <= (20); ++_i38)
        for (int _i37 = 1; _i37 <= (((64) - 1)); ++_i37)
          tabjno32(_i37, _i38, _i39, jo) = 0.0;
    for (int _i42 = 1; _i42 <= (3); ++_i42)
      for (int _i41 = 1; _i41 <= (20); ++_i41)
        for (int _i40 = 1; _i40 <= (((64) - 1)); ++_i40)
          tabjn2o(_i40, _i41, _i42, jo) = 0.0;
    for (int _i45 = 1; _i45 <= (3); ++_i45)
      for (int _i44 = 1; _i44 <= (20); ++_i44)
        for (int _i43 = 1; _i43 <= (((64) - 1)); ++_i43)
          tabjn2o5(_i43, _i44, _i45, jo) = 0.0;
    for (int _i48 = 1; _i48 <= (3); ++_i48)
      for (int _i47 = 1; _i47 <= (20); ++_i47)
        for (int _i46 = 1; _i46 <= (((64) - 1)); ++_i46)
          tabjhno3(_i46, _i47, _i48, jo) = 0.0;
    for (int _i51 = 1; _i51 <= (3); ++_i51)
      for (int _i50 = 1; _i50 <= (20); ++_i50)
        for (int _i49 = 1; _i49 <= (((64) - 1)); ++_i49)
          tabjpna(_i49, _i50, _i51, jo) = 0.0;
    for (int _i54 = 1; _i54 <= (3); ++_i54)
      for (int _i53 = 1; _i53 <= (20); ++_i53)
        for (int _i52 = 1; _i52 <= (((64) - 1)); ++_i52)
          tabjcnita(_i52, _i53, _i54, jo) = 0.0;
    for (int _i57 = 1; _i57 <= (3); ++_i57)
      for (int _i56 = 1; _i56 <= (20); ++_i56)
        for (int _i55 = 1; _i55 <= (((64) - 1)); ++_i55)
          tabjcnitb(_i55, _i56, _i57, jo) = 0.0;
    for (int _i60 = 1; _i60 <= (3); ++_i60)
      for (int _i59 = 1; _i59 <= (20); ++_i59)
        for (int _i58 = 1; _i58 <= (((64) - 1)); ++_i58)
          tabjh2o2(_i58, _i59, _i60, jo) = 0.0;
    for (int _i63 = 1; _i63 <= (3); ++_i63)
      for (int _i62 = 1; _i62 <= (20); ++_i62)
        for (int _i61 = 1; _i61 <= (((64) - 1)); ++_i61)
          tabjh2o(_i61, _i62, _i63, jo) = 0.0;
    for (int _i66 = 1; _i66 <= (3); ++_i66)
      for (int _i65 = 1; _i65 <= (20); ++_i65)
        for (int _i64 = 1; _i64 <= (((64) - 1)); ++_i64)
          tabjhocl(_i64, _i65, _i66, jo) = 0.0;
    for (int _i69 = 1; _i69 <= (3); ++_i69)
      for (int _i68 = 1; _i68 <= (20); ++_i68)
        for (int _i67 = 1; _i67 <= (((64) - 1)); ++_i67)
          tabjhcl(_i67, _i68, _i69, jo) = 0.0;
    for (int _i72 = 1; _i72 <= (3); ++_i72)
      for (int _i71 = 1; _i71 <= (20); ++_i71)
        for (int _i70 = 1; _i70 <= (((64) - 1)); ++_i70)
          tabjcl2o2(_i70, _i71, _i72, jo) = 0.0;
    for (int _i75 = 1; _i75 <= (3); ++_i75)
      for (int _i74 = 1; _i74 <= (20); ++_i74)
        for (int _i73 = 1; _i73 <= (((64) - 1)); ++_i73)
          tabjch3cl(_i73, _i74, _i75, jo) = 0.0;
    for (int _i78 = 1; _i78 <= (3); ++_i78)
      for (int _i77 = 1; _i77 <= (20); ++_i77)
        for (int _i76 = 1; _i76 <= (((64) - 1)); ++_i76)
          tabjccl4(_i76, _i77, _i78, jo) = 0.0;
    for (int _i81 = 1; _i81 <= (3); ++_i81)
      for (int _i80 = 1; _i80 <= (20); ++_i80)
        for (int _i79 = 1; _i79 <= (((64) - 1)); ++_i79)
          tabjf11(_i79, _i80, _i81, jo) = 0.0;
    for (int _i84 = 1; _i84 <= (3); ++_i84)
      for (int _i83 = 1; _i83 <= (20); ++_i83)
        for (int _i82 = 1; _i82 <= (((64) - 1)); ++_i82)
          tabjf12(_i82, _i83, _i84, jo) = 0.0;
    for (int _i87 = 1; _i87 <= (3); ++_i87)
      for (int _i86 = 1; _i86 <= (20); ++_i86)
        for (int _i85 = 1; _i85 <= (((64) - 1)); ++_i85)
          tabjf22(_i85, _i86, _i87, jo) = 0.0;
    for (int _i90 = 1; _i90 <= (3); ++_i90)
      for (int _i89 = 1; _i89 <= (20); ++_i89)
        for (int _i88 = 1; _i88 <= (((64) - 1)); ++_i88)
          tabjf113(_i88, _i89, _i90, jo) = 0.0;
    for (int _i93 = 1; _i93 <= (3); ++_i93)
      for (int _i92 = 1; _i92 <= (20); ++_i92)
        for (int _i91 = 1; _i91 <= (((64) - 1)); ++_i91)
          tabjbro(_i91, _i92, _i93, jo) = 0.0;
    for (int _i96 = 1; _i96 <= (3); ++_i96)
      for (int _i95 = 1; _i95 <= (20); ++_i95)
        for (int _i94 = 1; _i94 <= (((64) - 1)); ++_i94)
          tabjhobr(_i94, _i95, _i96, jo) = 0.0;
    for (int _i99 = 1; _i99 <= (3); ++_i99)
      for (int _i98 = 1; _i98 <= (20); ++_i98)
        for (int _i97 = 1; _i97 <= (((64) - 1)); ++_i97)
          tabjbrno3(_i97, _i98, _i99, jo) = 0.0;
    for (int _i102 = 1; _i102 <= (3); ++_i102)
      for (int _i101 = 1; _i101 <= (20); ++_i101)
        for (int _i100 = 1; _i100 <= (((64) - 1)); ++_i100)
          tabjbrcl(_i100, _i101, _i102, jo) = 0.0;
    for (int _i105 = 1; _i105 <= (3); ++_i105)
      for (int _i104 = 1; _i104 <= (20); ++_i104)
        for (int _i103 = 1; _i103 <= (((64) - 1)); ++_i103)
          tabjoclo(_i103, _i104, _i105, jo) = 0.0;
    for (int _i108 = 1; _i108 <= (3); ++_i108)
      for (int _i107 = 1; _i107 <= (20); ++_i107)
        for (int _i106 = 1; _i106 <= (((64) - 1)); ++_i106)
          tabjc2oa(_i106, _i107, _i108, jo) = 0.0;
    for (int _i111 = 1; _i111 <= (3); ++_i111)
      for (int _i110 = 1; _i110 <= (20); ++_i110)
        for (int _i109 = 1; _i109 <= (((64) - 1)); ++_i109)
          tabjc2ob(_i109, _i110, _i111, jo) = 0.0;
    for (int _i114 = 1; _i114 <= (3); ++_i114)
      for (int _i113 = 1; _i113 <= (20); ++_i113)
        for (int _i112 = 1; _i112 <= (((64) - 1)); ++_i112)
          tabjmhp(_i112, _i113, _i114, jo) = 0.0;
    for (int _i117 = 1; _i117 <= (3); ++_i117)
      for (int _i116 = 1; _i116 <= (20); ++_i116)
        for (int _i115 = 1; _i115 <= (((64) - 1)); ++_i115)
          tabjmcfm(_i115, _i116, _i117, jo) = 0.0;
    for (int _i120 = 1; _i120 <= (3); ++_i120)
      for (int _i119 = 1; _i119 <= (20); ++_i119)
        for (int _i118 = 1; _i118 <= (((64) - 1)); ++_i118)
          tabjch3br(_i118, _i119, _i120, jo) = 0.0;
    for (int _i123 = 1; _i123 <= (3); ++_i123)
      for (int _i122 = 1; _i122 <= (20); ++_i122)
        for (int _i121 = 1; _i121 <= (((64) - 1)); ++_i121)
          tabjf12b1(_i121, _i122, _i123, jo) = 0.0;
    for (int _i126 = 1; _i126 <= (3); ++_i126)
      for (int _i125 = 1; _i125 <= (20); ++_i125)
        for (int _i124 = 1; _i124 <= (((64) - 1)); ++_i124)
          tabjf13b1(_i124, _i125, _i126, jo) = 0.0;
    for (int _i129 = 1; _i129 <= (3); ++_i129)
      for (int _i128 = 1; _i128 <= (20); ++_i128)
        for (int _i127 = 1; _i127 <= (((64) - 1)); ++_i127)
          tabjcof2(_i127, _i128, _i129, jo) = 0.0;
    for (int _i132 = 1; _i132 <= (3); ++_i132)
      for (int _i131 = 1; _i131 <= (20); ++_i131)
        for (int _i130 = 1; _i130 <= (((64) - 1)); ++_i130)
          tabjcofcl(_i130, _i131, _i132, jo) = 0.0;
    for (int _i135 = 1; _i135 <= (3); ++_i135)
      for (int _i134 = 1; _i134 <= (20); ++_i134)
        for (int _i133 = 1; _i133 <= (((64) - 1)); ++_i133)
          tabjch4(_i133, _i134, _i135, jo) = 0.0;
    for (int _i138 = 1; _i138 <= (3); ++_i138)
      for (int _i137 = 1; _i137 <= (20); ++_i137)
        for (int _i136 = 1; _i136 <= (((64) - 1)); ++_i136)
          tabjco2(_i136, _i137, _i138, jo) = 0.0;
    for (int _i141 = 1; _i141 <= (3); ++_i141)
      for (int _i140 = 1; _i140 <= (20); ++_i140)
        for (int _i139 = 1; _i139 <= (((64) - 1)); ++_i139)
          tabjcos(_i139, _i140, _i141, jo) = 0.0;
    for (int _i144 = 1; _i144 <= (3); ++_i144)
      for (int _i143 = 1; _i143 <= (20); ++_i143)
        for (int _i142 = 1; _i142 <= (((64) - 1)); ++_i142)
          tabjcos(_i142, _i143, _i144, jo) = 0.0;
    for (int _i147 = 1; _i147 <= (3); ++_i147)
      for (int _i146 = 1; _i146 <= (20); ++_i146)
        for (int _i145 = 1; _i145 <= (((64) - 1)); ++_i145)
          tabjhono(_i145, _i146, _i147, jo) = 0.0;
    for (int _i150 = 1; _i150 <= (3); ++_i150)
      for (int _i149 = 1; _i149 <= (20); ++_i149)
        for (int _i148 = 1; _i148 <= (((64) - 1)); ++_i148)
          tabjmena(_i148, _i149, _i150, jo) = 0.0;
    for (int _i153 = 1; _i153 <= (3); ++_i153)
      for (int _i152 = 1; _i152 <= (20); ++_i152)
        for (int _i151 = 1; _i151 <= (((64) - 1)); ++_i151)
          tabjchbr3(_i151, _i152, _i153, jo) = 0.0;
    for (int _i156 = 1; _i156 <= (3); ++_i156)
      for (int _i155 = 1; _i155 <= (20); ++_i155)
        for (int _i154 = 1; _i154 <= (((64) - 1)); ++_i154)
          tabjdbrm(_i154, _i155, _i156, jo) = 0.0;
    for (int _i159 = 1; _i159 <= (3); ++_i159)
      for (int _i158 = 1; _i158 <= (20); ++_i158)
        for (int _i157 = 1; _i157 <= (((64) - 1)); ++_i157)
          tabjcs2(_i157, _i158, _i159, jo) = 0.0;
    for (int _i162 = 1; _i162 <= (3); ++_i162)
      for (int _i161 = 1; _i161 <= (20); ++_i161)
        for (int _i160 = 1; _i160 <= (((64) - 1)); ++_i160)
          tabjh2so4(_i160, _i161, _i162, jo) = 0.0;
    for (int _i165 = 1; _i165 <= (3); ++_i165)
      for (int _i164 = 1; _i164 <= (20); ++_i164)
        for (int _i163 = 1; _i163 <= (((64) - 1)); ++_i163)
          tabjso3(_i163, _i164, _i165, jo) = 0.0;
    lymana(ptr(tspo2), ptr(tabj2b), ptr(tabjh2o), ptr(tabjch4), ptr(quanta_in), jo);
    { const int _e166 = jptem;
    for (jt = 1; jt <= _e166; ++jt) {
      acsn2o5(tabt(jt), jpwav, ptr(wavenm), ptr(an2o5));
      acsn2o(tabt(jt), jpwav, ptr(wavenm), ptr(an2o));
      acsccl4(tabt(jt), jpwav, ptr(wavenm), ptr(accl4));
      acsf11(tabt(jt), ptr(wavenm), ptr(af11));
      acsf12(tabt(jt), ptr(wavenm), ptr(af12));
      acsf22(tabt(jt), jpwav, ptr(wavenm), ptr(af22));
      acsmc(tabt(jt), jpwav, ptr(wavenm), ptr(ach3cl));
      quanto12(tabt(jt), jpwav, ptr(wavenm), ptr(qeo1d));
      acso3(tabt(jt), jpwav, ptr(ao3));
      acshno3(tabt(jt), ptr(ahno3));
      acscnit(tabt(jt), ptr(wavenm), ptr(acnita), ptr(acnitb));
      acsh2o2(tabt(jt), jpwav, ptr(wavenm), ptr(ah2o2));
      acsbrcl(tabt(jt), jpwav, ptr(wavenm), ptr(abrcl));
      acsno2(tabt(jt), ptr(ano2));
      acscos(tabt(jt), ptr(aocs));
      acsmena(tabt(jt), ptr(amena));
      acsdbrm(tabt(jt), ptr(adbrm));
      acscs2(ptr(acs2));
      acsh2so4(ptr(ah2so4));
      acsso3(ptr(aso3));
      { const int _e167 = jplev;
      for (jl = 1; jl <= _e167; ++jl) {
        { const int _e168 = jpchi;
        for (jc = 1; jc <= _e168; ++jc) {
          acsno(tabang(jc), presc(jl), tspo2(jl, 1), ptr(ano));
          if ((tabang(jc) <= zenmax(jl))) {
            acssr(tspo2(jl, jc), jpwav, ptr(ao2sr));
          } else {
            { const int _e169 = jphi;
            for (jw = jplo; jw <= _e169; ++jw) {
              ao2sr(jw) = 0.0;
            } }
          }
          { const int _e170 = jphi;
          for (jw = jplo; jw <= _e170; ++jw) {
            factor(jw) = fmax2(0.0, tabs(jl, jc, jw));
          } }
          { const int _e171 = last_wn;
          for (jw = jplo; jw <= _e171; ++jw) {
            qu = (quanta_in(jw) * factor(jw));
            tabj2a(jl, jc, jt, jo) = (tabj2a(jl, jc, jt, jo) + (qu * ((ao2a(jw) + ao2sr(jw)))));
            tabj2b(jl, jc, jt, jo) = (tabj2b(jl, jc, jt, jo) + (qu * ao2b(jw)));
            tabj3(jl, jc, jt, jo) = (tabj3(jl, jc, jt, jo) + ((qu * ao3(jw)) * ((1.0 - qeo1d(jw)))));
            tabj3a(jl, jc, jt, jo) = (tabj3a(jl, jc, jt, jo) + ((qu * ao3(jw)) * qeo1d(jw)));
            tabjno2(jl, jc, jt, jo) = (tabjno2(jl, jc, jt, jo) + ((qu * ano2(jw)) * qeno2(jw)));
            tabjno(jl, jc, jt, jo) = (tabjno(jl, jc, jt, jo) + (qu * ano(jw)));
            tabjno31(jl, jc, jt, jo) = (tabjno31(jl, jc, jt, jo) + (qu * ano31(jw)));
            tabjno32(jl, jc, jt, jo) = (tabjno32(jl, jc, jt, jo) + (qu * ano32(jw)));
            tabjn2o(jl, jc, jt, jo) = (tabjn2o(jl, jc, jt, jo) + (qu * an2o(jw)));
            tabjn2o5(jl, jc, jt, jo) = (tabjn2o5(jl, jc, jt, jo) + (qu * an2o5(jw)));
            tabjhno3(jl, jc, jt, jo) = (tabjhno3(jl, jc, jt, jo) + (qu * ahno3(jw)));
            tabjpna(jl, jc, jt, jo) = (tabjpna(jl, jc, jt, jo) + (qu * apna(jw)));
            tabjcnita(jl, jc, jt, jo) = (tabjcnita(jl, jc, jt, jo) + (qu * acnita(jw)));
            tabjcnitb(jl, jc, jt, jo) = (tabjcnitb(jl, jc, jt, jo) + (qu * acnitb(jw)));
            tabjh2o2(jl, jc, jt, jo) = (tabjh2o2(jl, jc, jt, jo) + (qu * ah2o2(jw)));
            tabjh2o(jl, jc, jt, jo) = (tabjh2o(jl, jc, jt, jo) + (qu * ah2o(jw)));
            tabjhocl(jl, jc, jt, jo) = (tabjhocl(jl, jc, jt, jo) + (qu * ahocl(jw)));
            tabjhcl(jl, jc, jt, jo) = (tabjhcl(jl, jc, jt, jo) + (qu * ahcl(jw)));
            tabjcl2o2(jl, jc, jt, jo) = (tabjcl2o2(jl, jc, jt, jo) + (qu * acl2o2(jw)));
            tabjch3cl(jl, jc, jt, jo) = (tabjch3cl(jl, jc, jt, jo) + (qu * ach3cl(jw)));
            tabjccl4(jl, jc, jt, jo) = (tabjccl4(jl, jc, jt, jo) + (qu * accl4(jw)));
            tabjf11(jl, jc, jt, jo) = (tabjf11(jl, jc, jt, jo) + (qu * af11(jw)));
            tabjf12(jl, jc, jt, jo) = (tabjf12(jl, jc, jt, jo) + (qu * af12(jw)));
            tabjf22(jl, jc, jt, jo) = (tabjf22(jl, jc, jt, jo) + (qu * af22(jw)));
            tabjf113(jl, jc, jt, jo) = (tabjf113(jl, jc, jt, jo) + (qu * af113(jw)));
            tabjbro(jl, jc, jt, jo) = (tabjbro(jl, jc, jt, jo) + (qu * abro(jw)));
            tabjhobr(jl, jc, jt, jo) = (tabjhobr(jl, jc, jt, jo) + (qu * ahobr(jw)));
            tabjbrno3(jl, jc, jt, jo) = (tabjbrno3(jl, jc, jt, jo) + (qu * abrno3(jw)));
            tabjbrcl(jl, jc, jt, jo) = (tabjbrcl(jl, jc, jt, jo) + (qu * abrcl(jw)));
            tabjoclo(jl, jc, jt, jo) = (tabjoclo(jl, jc, jt, jo) + (qu * aoclo(jw)));
            tabjc2oa(jl, jc, jt, jo) = (tabjc2oa(jl, jc, jt, jo) + (qu * ac2oa(jw)));
            tabjc2ob(jl, jc, jt, jo) = (tabjc2ob(jl, jc, jt, jo) + (qu * ac2ob(jw)));
            tabjmhp(jl, jc, jt, jo) = (tabjmhp(jl, jc, jt, jo) + (qu * amhp(jw)));
            tabjch3br(jl, jc, jt, jo) = (tabjch3br(jl, jc, jt, jo) + (qu * ach3br(jw)));
            tabjf12b1(jl, jc, jt, jo) = (tabjf12b1(jl, jc, jt, jo) + (qu * af12b1(jw)));
            tabjf13b1(jl, jc, jt, jo) = (tabjf13b1(jl, jc, jt, jo) + (qu * af13b1(jw)));
            tabjcof2(jl, jc, jt, jo) = (tabjcof2(jl, jc, jt, jo) + (qu * acof2(jw)));
            tabjcofcl(jl, jc, jt, jo) = (tabjcofcl(jl, jc, jt, jo) + (qu * acofcl(jw)));
            tabjmcfm(jl, jc, jt, jo) = (tabjmcfm(jl, jc, jt, jo) + (qu * amcfm(jw)));
            tabjch4(jl, jc, jt, jo) = (tabjch4(jl, jc, jt, jo) + (qu * ach4(jw)));
            tabjco2(jl, jc, jt, jo) = (tabjco2(jl, jc, jt, jo) + (qu * aco2(jw)));
            tabjcos(jl, jc, jt, jo) = (tabjcos(jl, jc, jt, jo) + (qu * aocs(jw)));
            tabjhono(jl, jc, jt, jo) = (tabjhono(jl, jc, jt, jo) + (qu * ahono(jw)));
            tabjmena(jl, jc, jt, jo) = (tabjmena(jl, jc, jt, jo) + (qu * amena(jw)));
            tabjchbr3(jl, jc, jt, jo) = (tabjchbr3(jl, jc, jt, jo) + (qu * achbr3(jw)));
            tabjdbrm(jl, jc, jt, jo) = (tabjdbrm(jl, jc, jt, jo) + (qu * adbrm(jw)));
            tabjcs2(jl, jc, jt, jo) = (tabjcs2(jl, jc, jt, jo) + (qu * acs2(jw)));
            tabjh2so4(jl, jc, jt, jo) = (tabjh2so4(jl, jc, jt, jo) + (qu * ah2so4(jw)));
            tabjso3(jl, jc, jt, jo) = (tabjso3(jl, jc, jt, jo) + (qu * aso3(jw)));
          } }
        } }
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
