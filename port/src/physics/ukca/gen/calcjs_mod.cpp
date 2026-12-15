// calcjs_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/calcjs_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_um_dissoc_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/modules/ukca_tbjs_mod.hpp"
#include "physics/ukca/modules/ukca_parpho_mod.hpp"

namespace lfric::physics::uk {

// calcjs (calcjs_mod.f90 lines 48-1270)
void calcjs(int ihmin, int ihmax, double* f_p, double* ppa_p, double* t_p, double* o3col_p, int lnt) {
  using ukca_um_dissoc_mod::ajhno3;
  using ukca_um_dissoc_mod::ajpna;
  using ukca_um_dissoc_mod::ajh2o2;
  using ukca_um_dissoc_mod::aj2a;
  using ukca_um_dissoc_mod::aj2b;
  using ukca_um_dissoc_mod::aj3;
  using ukca_um_dissoc_mod::aj3a;
  using ukca_um_dissoc_mod::ajcnita;
  using ukca_um_dissoc_mod::ajcnitb;
  using ukca_um_dissoc_mod::ajbrno3;
  using ukca_um_dissoc_mod::ajbrcl;
  using ukca_um_dissoc_mod::ajoclo;
  using ukca_um_dissoc_mod::ajcl2o2;
  using ukca_um_dissoc_mod::ajhocl;
  using ukca_um_dissoc_mod::ajno;
  using ukca_um_dissoc_mod::ajno2;
  using ukca_um_dissoc_mod::ajn2o5;
  using ukca_um_dissoc_mod::ajno31;
  using ukca_um_dissoc_mod::ajno32;
  using ukca_um_dissoc_mod::ajbro;
  using ukca_um_dissoc_mod::ajhcl;
  using ukca_um_dissoc_mod::ajn2o;
  using ukca_um_dissoc_mod::ajhobr;
  using ukca_um_dissoc_mod::ajf11;
  using ukca_um_dissoc_mod::ajf12;
  using ukca_um_dissoc_mod::ajh2o;
  using ukca_um_dissoc_mod::ajccl4;
  using ukca_um_dissoc_mod::ajf113;
  using ukca_um_dissoc_mod::ajf22;
  using ukca_um_dissoc_mod::ajch3cl;
  using ukca_um_dissoc_mod::ajc2oa;
  using ukca_um_dissoc_mod::ajc2ob;
  using ukca_um_dissoc_mod::ajmhp;
  using ukca_um_dissoc_mod::ajch3br;
  using ukca_um_dissoc_mod::ajmcfm;
  using ukca_um_dissoc_mod::ajch4;
  using ukca_um_dissoc_mod::ajf12b1;
  using ukca_um_dissoc_mod::ajf13b1;
  using ukca_um_dissoc_mod::ajcof2;
  using ukca_um_dissoc_mod::ajcofcl;
  using ukca_um_dissoc_mod::ajco2;
  using ukca_um_dissoc_mod::ajcos;
  using ukca_um_dissoc_mod::ajhono;
  using ukca_um_dissoc_mod::ajmena;
  using ukca_um_dissoc_mod::ajchbr3;
  using ukca_um_dissoc_mod::ajdbrm;
  using ukca_um_dissoc_mod::ajcs2;
  using ukca_um_dissoc_mod::ajh2so4;
  using ukca_um_dissoc_mod::ajso3;
  const auto& pi = photol_constants_mod::const_pi;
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
  using ukca_parpho_mod::jplev;
  using ukca_parpho_mod::jpchi;
  using ukca_parpho_mod::jps90;
  using ukca_parpho_mod::jpchin;
  using ukca_parpho_mod::jptem;
  using ukca_parpho_mod::jpo3p;
  using ukca_parpho_mod::szamax;
  using ukca_parpho_mod::tmin;
  using ukca_parpho_mod::tmax;
  using ukca_parpho_mod::o3min;
  using ukca_parpho_mod::o3max;
  V1<double> f{f_p, 1};
  V1<double> ppa{ppa_p, 1};
  V1<double> t{t_p, 1};
  V1<double> o3col{o3col_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CALCJS";
  [[maybe_unused]] int ih = uninit_value<int>();
  [[maybe_unused]] double csup = uninit_value<double>();
  [[maybe_unused]] double dlnp = uninit_value<double>();
  [[maybe_unused]] double tdif = uninit_value<double>();
  [[maybe_unused]] double o3dif = uninit_value<double>();
  [[maybe_unused]] double radint = uninit_value<double>();
  [[maybe_unused]] double cosint = uninit_value<double>();
  [[maybe_unused]] A1<int> jx(1, lnt);
  [[maybe_unused]] A1<int> jxp1(1, lnt);
  [[maybe_unused]] A1<int> jy(1, lnt);
  [[maybe_unused]] A1<int> jyp1(1, lnt);
  [[maybe_unused]] A1<int> jz(1, lnt);
  [[maybe_unused]] A1<int> jzp1(1, lnt);
  [[maybe_unused]] A1<int> jo(1, lnt);
  [[maybe_unused]] A1<int> jop1(1, lnt);
  [[maybe_unused]] int jx_0 = uninit_value<int>();
  [[maybe_unused]] int jxp1_0 = uninit_value<int>();
  [[maybe_unused]] int jy_0 = uninit_value<int>();
  [[maybe_unused]] int jyp1_0 = uninit_value<int>();
  [[maybe_unused]] int jz_0 = uninit_value<int>();
  [[maybe_unused]] int jzp1_0 = uninit_value<int>();
  [[maybe_unused]] int jo_0 = uninit_value<int>();
  [[maybe_unused]] int jop1_0 = uninit_value<int>();
  [[maybe_unused]] A1<double> angle(1, lnt);
  [[maybe_unused]] A1<double> o3fac(1, lnt);
  [[maybe_unused]] A1<double> p(1, lnt);
  [[maybe_unused]] A1<double> tu(1, lnt);
  [[maybe_unused]] A1<double> zo(1, lnt);
  [[maybe_unused]] A1<double> zx(1, lnt);
  [[maybe_unused]] A1<double> zy(1, lnt);
  [[maybe_unused]] A1<double> zz(1, lnt);
  [[maybe_unused]] A1<double> co(1, lnt);
  [[maybe_unused]] A1<double> cx(1, lnt);
  [[maybe_unused]] A1<double> cy(1, lnt);
  [[maybe_unused]] A1<double> cz(1, lnt);
  [[maybe_unused]] A1<double> w1(1, lnt);
  [[maybe_unused]] A1<double> w2(1, lnt);
  [[maybe_unused]] A1<double> w3(1, lnt);
  [[maybe_unused]] A1<double> w4(1, lnt);
  [[maybe_unused]] A1<double> w5(1, lnt);
  [[maybe_unused]] A1<double> w6(1, lnt);
  [[maybe_unused]] A1<double> w7(1, lnt);
  [[maybe_unused]] A1<double> w8(1, lnt);
  [[maybe_unused]] A1<double> w9(1, lnt);
  [[maybe_unused]] A1<double> w10(1, lnt);
  [[maybe_unused]] A1<double> w11(1, lnt);
  [[maybe_unused]] A1<double> w12(1, lnt);
  [[maybe_unused]] A1<double> w13(1, lnt);
  [[maybe_unused]] A1<double> w14(1, lnt);
  [[maybe_unused]] A1<double> w15(1, lnt);
  [[maybe_unused]] A1<double> w16(1, lnt);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  cosint = (1.0 / static_cast<double>(((jpchi - 1) - jps90)));
  radint = ((((szamax - 90.0)) * pi) / ((180.0 * static_cast<double>(jps90))));
  { const int _e1 = ihmax;
  for (ih = ihmin; ih <= _e1; ++ih) {
    p(ih) = (ppa(ih) * 0.01);
    p(ih) = fmin2(p(ih), tabpres(1));
    p(ih) = fmax2(p(ih), tabpres(jplev));
    tu(ih) = t(ih);
    tu(ih) = fmin2(tu(ih), tmax);
    tu(ih) = fmax2(tu(ih), tmin);
    angle(ih) = std::acos(f(ih));
  } }
  dlnp = (((std::log(tabpres(1)) - std::log(tabpres(jplev)))) / static_cast<double>((jplev - 1)));
  { const int _e2 = ihmax;
  for (ih = ihmin; ih <= _e2; ++ih) {
    jx(ih) = (static_cast<int>((((std::log(tabpres(1)) - std::log(p(ih)))) / dlnp)) + 1);
    if ((angle(ih) < tabang(jpchin))) {
      jy(ih) = (static_cast<int>((((1.0 - f(ih))) / cosint)) + 1);
    } else {
      jy(ih) = (jpchin + static_cast<int>((((angle(ih) - (0.5 * pi))) / radint)));
    }
  } }
  if ((jptem == 1)) {
    { const int _e3 = ihmax;
    for (ih = ihmin; ih <= _e3; ++ih) {
      jz(ih) = 1;
    } }
  } else {
    tdif = (((tmax - tmin)) / static_cast<double>((jptem - 1)));
    { const int _e4 = ihmax;
    for (ih = ihmin; ih <= _e4; ++ih) {
      jz(ih) = (static_cast<int>((((tu(ih) - tmin)) / tdif)) + 1);
    } }
  }
  if ((jpo3p == 1)) {
    { const int _e5 = ihmax;
    for (ih = ihmin; ih <= _e5; ++ih) {
      jo(ih) = 1;
    } }
  } else {
    o3dif = (((o3max - o3min)) / static_cast<double>((jpo3p - 1)));
    { const int _e6 = ihmax;
    for (ih = ihmin; ih <= _e6; ++ih) {
      csup = (((p(ih) - tabpres(jx(ih)))) / ((tabpres((jx(ih) + 1)) - tabpres(jx(ih)))));
      o3fac(ih) = (o3col(ih) / (((((1.0 - csup)) * sao3c(jx(ih))) + (csup * sao3c((jx(ih) + 1))))));
      o3fac(ih) = fmin2(o3fac(ih), o3max);
      o3fac(ih) = fmax2(o3fac(ih), o3min);
      jo(ih) = (static_cast<int>((((o3fac(ih) - o3min)) / o3dif)) + 1);
    } }
  }
  { const int _e7 = ihmax;
  for (ih = ihmin; ih <= _e7; ++ih) {
    jx(ih) = std::max<int>(jx(ih), 1);
    jx(ih) = std::min<int>(jx(ih), (jplev - 1));
    jy(ih) = std::max<int>(jy(ih), 1);
    jy(ih) = std::min<int>(jy(ih), (jpchi - 1));
    jz(ih) = std::max<int>(jz(ih), 1);
    jz(ih) = std::min<int>(jz(ih), (jptem - 1));
    jo(ih) = std::max<int>(jo(ih), 1);
    jo(ih) = std::min<int>(jo(ih), (jpo3p - 1));
    jz(ih) = std::max<int>(jz(ih), 1);
    jo(ih) = std::max<int>(jo(ih), 1);
    jxp1(ih) = (jx(ih) + 1);
    jyp1(ih) = (jy(ih) + 1);
    jzp1(ih) = std::min<int>((jz(ih) + 1), jptem);
    jop1(ih) = std::min<int>((jo(ih) + 1), jpo3p);
  } }
  { const int _e8 = ihmax;
  for (ih = ihmin; ih <= _e8; ++ih) {
    zx(ih) = (((std::log(p(ih)) - std::log(tabpres(jx(ih))))) / ((std::log(tabpres(jxp1(ih))) - std::log(tabpres(jx(ih))))));
    zy(ih) = (((angle(ih) - tabang(jy(ih)))) / ((tabang(jyp1(ih)) - tabang(jy(ih)))));
    if ((jptem == 1)) {
      zz(ih) = 1.0;
    } else {
      zz(ih) = (((tu(ih) - tabt(jz(ih)))) / ((tabt(jzp1(ih)) - tabt(jz(ih)))));
    }
    if ((jpo3p == 1)) {
      zo(ih) = 1.0;
    } else {
      zo(ih) = (((o3fac(ih) - tabo3(jo(ih)))) / ((tabo3(jop1(ih)) - tabo3(jo(ih)))));
    }
    cx(ih) = (1.0 - zx(ih));
    cy(ih) = (1.0 - zy(ih));
    cz(ih) = (1.0 - zz(ih));
    co(ih) = (1.0 - zo(ih));
  } }
  { const int _e9 = ihmax;
  for (ih = ihmin; ih <= _e9; ++ih) {
    w1(ih) = (((cx(ih) * cy(ih)) * cz(ih)) * co(ih));
    w2(ih) = (((zx(ih) * cy(ih)) * cz(ih)) * co(ih));
    w3(ih) = (((zx(ih) * zy(ih)) * cz(ih)) * co(ih));
    w4(ih) = (((cx(ih) * zy(ih)) * cz(ih)) * co(ih));
    w5(ih) = (((cx(ih) * cy(ih)) * zz(ih)) * co(ih));
    w6(ih) = (((zx(ih) * cy(ih)) * zz(ih)) * co(ih));
    w7(ih) = (((zx(ih) * zy(ih)) * zz(ih)) * co(ih));
    w8(ih) = (((cx(ih) * zy(ih)) * zz(ih)) * co(ih));
    w9(ih) = (((cx(ih) * cy(ih)) * cz(ih)) * zo(ih));
    w10(ih) = (((zx(ih) * cy(ih)) * cz(ih)) * zo(ih));
    w11(ih) = (((zx(ih) * zy(ih)) * cz(ih)) * zo(ih));
    w12(ih) = (((cx(ih) * zy(ih)) * cz(ih)) * zo(ih));
    w13(ih) = (((cx(ih) * cy(ih)) * zz(ih)) * zo(ih));
    w14(ih) = (((zx(ih) * cy(ih)) * zz(ih)) * zo(ih));
    w15(ih) = (((zx(ih) * zy(ih)) * zz(ih)) * zo(ih));
    w16(ih) = (((cx(ih) * zy(ih)) * zz(ih)) * zo(ih));
  } }
  { const int _e10 = ihmax;
  for (ih = ihmin; ih <= _e10; ++ih) {
    if ((angle(ih) <= tabang(jpchi))) {
      jx_0 = jx(ih);
      jy_0 = jy(ih);
      jz_0 = jz(ih);
      jo_0 = jo(ih);
      jxp1_0 = jxp1(ih);
      jyp1_0 = jyp1(ih);
      jzp1_0 = jzp1(ih);
      jop1_0 = jop1(ih);
      aj2a(ih) = ((((((((((((((((w1(ih) * tabj2a(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabj2a(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabj2a(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabj2a(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabj2a(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabj2a(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabj2a(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabj2a(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabj2a(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabj2a(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabj2a(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabj2a(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabj2a(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabj2a(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabj2a(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabj2a(jx_0, jyp1_0, jzp1_0, jop1_0)));
      aj2b(ih) = ((((((((((((((((w1(ih) * tabj2b(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabj2b(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabj2b(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabj2b(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabj2b(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabj2b(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabj2b(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabj2b(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabj2b(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabj2b(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabj2b(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabj2b(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabj2b(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabj2b(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabj2b(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabj2b(jx_0, jyp1_0, jzp1_0, jop1_0)));
      aj3(ih) = ((((((((((((((((w1(ih) * tabj3(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabj3(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabj3(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabj3(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabj3(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabj3(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabj3(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabj3(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabj3(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabj3(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabj3(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabj3(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabj3(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabj3(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabj3(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabj3(jx_0, jyp1_0, jzp1_0, jop1_0)));
      aj3a(ih) = ((((((((((((((((w1(ih) * tabj3a(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabj3a(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabj3a(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabj3a(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabj3a(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabj3a(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabj3a(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabj3a(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabj3a(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabj3a(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabj3a(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabj3a(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabj3a(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabj3a(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabj3a(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabj3a(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajno(ih) = ((((((((((((((((w1(ih) * tabjno(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjno(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjno(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjno(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjno(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjno(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjno(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjno(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjno(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjno(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjno(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjno(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjno(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjno(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjno(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjno(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajno2(ih) = ((((((((((((((((w1(ih) * tabjno2(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjno2(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjno2(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjno2(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjno2(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjno2(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjno2(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjno2(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjno2(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjno2(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjno2(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjno2(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjno2(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjno2(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjno2(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjno2(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajno31(ih) = ((((((((((((((((w1(ih) * tabjno31(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjno31(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjno31(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjno31(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjno31(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjno31(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjno31(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjno31(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjno31(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjno31(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjno31(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjno31(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjno31(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjno31(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjno31(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjno31(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajno32(ih) = ((((((((((((((((w1(ih) * tabjno32(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjno32(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjno32(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjno32(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjno32(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjno32(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjno32(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjno32(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjno32(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjno32(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjno32(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjno32(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjno32(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjno32(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjno32(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjno32(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajn2o(ih) = ((((((((((((((((w1(ih) * tabjn2o(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjn2o(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjn2o(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjn2o(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjn2o(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjn2o(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjn2o(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjn2o(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjn2o(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjn2o(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjn2o(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjn2o(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjn2o(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjn2o(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjn2o(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjn2o(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajn2o5(ih) = ((((((((((((((((w1(ih) * tabjn2o5(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjn2o5(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjn2o5(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjn2o5(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjn2o5(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjn2o5(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjn2o5(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjn2o5(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjn2o5(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjn2o5(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjn2o5(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjn2o5(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjn2o5(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjn2o5(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjn2o5(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjn2o5(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajhno3(ih) = ((((((((((((((((w1(ih) * tabjhno3(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjhno3(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjhno3(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjhno3(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjhno3(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjhno3(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjhno3(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjhno3(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjhno3(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjhno3(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjhno3(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjhno3(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjhno3(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjhno3(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjhno3(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjhno3(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcnita(ih) = ((((((((((((((((w1(ih) * tabjcnita(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcnita(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcnita(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcnita(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcnita(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcnita(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcnita(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcnita(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcnita(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcnita(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcnita(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcnita(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcnita(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcnita(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcnita(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcnita(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcnitb(ih) = ((((((((((((((((w1(ih) * tabjcnitb(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcnitb(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcnitb(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcnitb(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcnitb(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcnitb(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcnitb(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcnitb(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcnitb(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcnitb(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcnitb(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcnitb(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcnitb(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcnitb(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcnitb(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcnitb(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajpna(ih) = ((((((((((((((((w1(ih) * tabjpna(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjpna(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjpna(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjpna(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjpna(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjpna(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjpna(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjpna(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjpna(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjpna(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjpna(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjpna(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjpna(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjpna(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjpna(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjpna(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajh2o2(ih) = ((((((((((((((((w1(ih) * tabjh2o2(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjh2o2(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjh2o2(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjh2o2(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjh2o2(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjh2o2(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjh2o2(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjh2o2(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjh2o2(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjh2o2(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjh2o2(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjh2o2(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjh2o2(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjh2o2(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjh2o2(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjh2o2(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajh2o(ih) = ((((((((((((((((w1(ih) * tabjh2o(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjh2o(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjh2o(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjh2o(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjh2o(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjh2o(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjh2o(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjh2o(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjh2o(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjh2o(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjh2o(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjh2o(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjh2o(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjh2o(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjh2o(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjh2o(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajhocl(ih) = ((((((((((((((((w1(ih) * tabjhocl(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjhocl(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjhocl(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjhocl(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjhocl(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjhocl(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjhocl(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjhocl(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjhocl(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjhocl(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjhocl(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjhocl(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjhocl(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjhocl(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjhocl(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjhocl(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajhcl(ih) = ((((((((((((((((w1(ih) * tabjhcl(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjhcl(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjhcl(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjhcl(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjhcl(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjhcl(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjhcl(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjhcl(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjhcl(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjhcl(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjhcl(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjhcl(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjhcl(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjhcl(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjhcl(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjhcl(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcl2o2(ih) = ((((((((((((((((w1(ih) * tabjcl2o2(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcl2o2(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcl2o2(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcl2o2(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcl2o2(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcl2o2(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcl2o2(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcl2o2(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcl2o2(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcl2o2(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcl2o2(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcl2o2(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcl2o2(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcl2o2(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcl2o2(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcl2o2(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajbro(ih) = ((((((((((((((((w1(ih) * tabjbro(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjbro(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjbro(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjbro(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjbro(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjbro(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjbro(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjbro(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjbro(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjbro(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjbro(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjbro(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjbro(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjbro(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjbro(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjbro(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajbrcl(ih) = ((((((((((((((((w1(ih) * tabjbrcl(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjbrcl(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjbrcl(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjbrcl(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjbrcl(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjbrcl(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjbrcl(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjbrcl(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjbrcl(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjbrcl(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjbrcl(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjbrcl(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjbrcl(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjbrcl(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjbrcl(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjbrcl(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajco2(ih) = ((((((((((((((((w1(ih) * tabjco2(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjco2(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjco2(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjco2(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjco2(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjco2(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjco2(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjco2(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjco2(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjco2(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjco2(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjco2(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjco2(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjco2(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjco2(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjco2(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcos(ih) = ((((((((((((((((w1(ih) * tabjcos(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcos(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcos(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcos(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcos(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcos(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcos(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcos(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcos(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcos(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcos(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcos(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcos(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcos(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcos(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcos(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajhono(ih) = ((((((((((((((((w1(ih) * tabjhono(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjhono(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjhono(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjhono(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjhono(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjhono(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjhono(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjhono(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjhono(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjhono(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjhono(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjhono(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjhono(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjhono(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjhono(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjhono(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajmena(ih) = ((((((((((((((((w1(ih) * tabjmena(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjmena(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjmena(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjmena(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjmena(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjmena(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjmena(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjmena(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjmena(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjmena(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjmena(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjmena(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjmena(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjmena(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjmena(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjmena(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajchbr3(ih) = ((((((((((((((((w1(ih) * tabjchbr3(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjchbr3(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjchbr3(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjchbr3(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjchbr3(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjchbr3(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjchbr3(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjchbr3(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjchbr3(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjchbr3(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjchbr3(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjchbr3(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjchbr3(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjchbr3(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjchbr3(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjchbr3(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajdbrm(ih) = ((((((((((((((((w1(ih) * tabjdbrm(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjdbrm(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjdbrm(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjdbrm(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjdbrm(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjdbrm(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjdbrm(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjdbrm(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjdbrm(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjdbrm(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjdbrm(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjdbrm(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjdbrm(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjdbrm(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjdbrm(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjdbrm(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcs2(ih) = ((((((((((((((((w1(ih) * tabjcs2(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcs2(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcs2(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcs2(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcs2(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcs2(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcs2(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcs2(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcs2(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcs2(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcs2(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcs2(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcs2(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcs2(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcs2(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcs2(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajh2so4(ih) = ((((((((((((((((w1(ih) * tabjh2so4(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjh2so4(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjh2so4(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjh2so4(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjh2so4(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjh2so4(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjh2so4(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjh2so4(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjh2so4(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjh2so4(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjh2so4(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjh2so4(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjh2so4(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjh2so4(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjh2so4(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjh2so4(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajso3(ih) = ((((((((((((((((w1(ih) * tabjso3(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjso3(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjso3(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjso3(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjso3(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjso3(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjso3(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjso3(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjso3(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjso3(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjso3(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjso3(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjso3(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjso3(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjso3(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjso3(jx_0, jyp1_0, jzp1_0, jop1_0)));
    } else {
      aj2a(ih) = 0.0;
      aj2b(ih) = 0.0;
      aj3(ih) = 0.0;
      aj3a(ih) = 0.0;
      ajno(ih) = 0.0;
      ajno2(ih) = 0.0;
      ajno31(ih) = 0.0;
      ajno32(ih) = 0.0;
      ajn2o(ih) = 0.0;
      ajn2o5(ih) = 0.0;
      ajhno3(ih) = 0.0;
      ajcnita(ih) = 0.0;
      ajcnitb(ih) = 0.0;
      ajpna(ih) = 0.0;
      ajh2o2(ih) = 0.0;
      ajh2o(ih) = 0.0;
      ajhocl(ih) = 0.0;
      ajhcl(ih) = 0.0;
      ajcl2o2(ih) = 0.0;
      ajbro(ih) = 0.0;
      ajbrcl(ih) = 0.0;
      ajco2(ih) = 0.0;
      ajcos(ih) = 0.0;
      ajhono(ih) = 0.0;
      ajmena(ih) = 0.0;
      ajchbr3(ih) = 0.0;
      ajdbrm(ih) = 0.0;
      ajcs2(ih) = 0.0;
      ajh2so4(ih) = 0.0;
      ajso3(ih) = 0.0;
    }
  } }
  { const int _e11 = ihmax;
  for (ih = ihmin; ih <= _e11; ++ih) {
    if ((angle(ih) <= tabang(jpchi))) {
      jx_0 = jx(ih);
      jy_0 = jy(ih);
      jz_0 = jz(ih);
      jo_0 = jo(ih);
      jxp1_0 = jxp1(ih);
      jyp1_0 = jyp1(ih);
      jzp1_0 = jzp1(ih);
      jop1_0 = jop1(ih);
      ajbrno3(ih) = ((((((((((((((((w1(ih) * tabjbrno3(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjbrno3(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjbrno3(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjbrno3(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjbrno3(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjbrno3(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjbrno3(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjbrno3(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjbrno3(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjbrno3(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjbrno3(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjbrno3(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjbrno3(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjbrno3(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjbrno3(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjbrno3(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajhobr(ih) = ((((((((((((((((w1(ih) * tabjhobr(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjhobr(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjhobr(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjhobr(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjhobr(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjhobr(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjhobr(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjhobr(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjhobr(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjhobr(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjhobr(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjhobr(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjhobr(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjhobr(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjhobr(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjhobr(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajoclo(ih) = ((((((((((((((((w1(ih) * tabjoclo(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjoclo(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjoclo(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjoclo(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjoclo(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjoclo(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjoclo(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjoclo(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjoclo(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjoclo(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjoclo(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjoclo(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjoclo(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjoclo(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjoclo(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjoclo(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajc2oa(ih) = ((((((((((((((((w1(ih) * tabjc2oa(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjc2oa(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjc2oa(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjc2oa(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjc2oa(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjc2oa(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjc2oa(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjc2oa(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjc2oa(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjc2oa(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjc2oa(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjc2oa(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjc2oa(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjc2oa(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjc2oa(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjc2oa(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajc2ob(ih) = ((((((((((((((((w1(ih) * tabjc2ob(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjc2ob(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjc2ob(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjc2ob(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjc2ob(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjc2ob(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjc2ob(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjc2ob(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjc2ob(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjc2ob(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjc2ob(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjc2ob(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjc2ob(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjc2ob(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjc2ob(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjc2ob(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajmhp(ih) = ((((((((((((((((w1(ih) * tabjmhp(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjmhp(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjmhp(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjmhp(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjmhp(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjmhp(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjmhp(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjmhp(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjmhp(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjmhp(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjmhp(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjmhp(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjmhp(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjmhp(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjmhp(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjmhp(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajch3cl(ih) = ((((((((((((((((w1(ih) * tabjch3cl(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjch3cl(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjch3cl(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjch3cl(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjch3cl(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjch3cl(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjch3cl(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjch3cl(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjch3cl(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjch3cl(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjch3cl(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjch3cl(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjch3cl(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjch3cl(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjch3cl(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjch3cl(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajmcfm(ih) = ((((((((((((((((w1(ih) * tabjmcfm(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjmcfm(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjmcfm(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjmcfm(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjmcfm(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjmcfm(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjmcfm(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjmcfm(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjmcfm(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjmcfm(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjmcfm(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjmcfm(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjmcfm(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjmcfm(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjmcfm(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjmcfm(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajf11(ih) = ((((((((((((((((w1(ih) * tabjf11(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjf11(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjf11(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjf11(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjf11(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjf11(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjf11(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjf11(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjf11(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjf11(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjf11(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjf11(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjf11(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjf11(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjf11(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjf11(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajf12(ih) = ((((((((((((((((w1(ih) * tabjf12(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjf12(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjf12(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjf12(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjf12(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjf12(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjf12(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjf12(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjf12(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjf12(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjf12(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjf12(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjf12(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjf12(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjf12(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjf12(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajf22(ih) = ((((((((((((((((w1(ih) * tabjf22(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjf22(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjf22(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjf22(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjf22(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjf22(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjf22(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjf22(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjf22(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjf22(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjf22(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjf22(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjf22(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjf22(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjf22(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjf22(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajf113(ih) = ((((((((((((((((w1(ih) * tabjf113(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjf113(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjf113(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjf113(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjf113(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjf113(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjf113(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjf113(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjf113(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjf113(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjf113(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjf113(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjf113(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjf113(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjf113(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjf113(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajccl4(ih) = ((((((((((((((((w1(ih) * tabjccl4(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjccl4(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjccl4(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjccl4(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjccl4(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjccl4(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjccl4(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjccl4(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjccl4(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjccl4(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjccl4(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjccl4(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjccl4(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjccl4(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjccl4(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjccl4(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajch3br(ih) = ((((((((((((((((w1(ih) * tabjch3br(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjch3br(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjch3br(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjch3br(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjch3br(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjch3br(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjch3br(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjch3br(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjch3br(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjch3br(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjch3br(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjch3br(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjch3br(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjch3br(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjch3br(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjch3br(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajf12b1(ih) = ((((((((((((((((w1(ih) * tabjf12b1(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjf12b1(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjf12b1(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjf12b1(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjf12b1(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjf12b1(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjf12b1(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjf12b1(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjf12b1(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjf12b1(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjf12b1(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjf12b1(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjf12b1(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjf12b1(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjf12b1(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjf12b1(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajf13b1(ih) = ((((((((((((((((w1(ih) * tabjf13b1(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjf13b1(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjf13b1(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjf13b1(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjf13b1(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjf13b1(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjf13b1(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjf13b1(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjf13b1(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjf13b1(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjf13b1(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjf13b1(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjf13b1(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjf13b1(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjf13b1(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjf13b1(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcof2(ih) = ((((((((((((((((w1(ih) * tabjcof2(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcof2(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcof2(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcof2(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcof2(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcof2(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcof2(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcof2(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcof2(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcof2(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcof2(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcof2(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcof2(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcof2(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcof2(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcof2(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajcofcl(ih) = ((((((((((((((((w1(ih) * tabjcofcl(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjcofcl(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjcofcl(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjcofcl(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjcofcl(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjcofcl(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjcofcl(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjcofcl(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjcofcl(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjcofcl(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjcofcl(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjcofcl(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjcofcl(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjcofcl(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjcofcl(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjcofcl(jx_0, jyp1_0, jzp1_0, jop1_0)));
      ajch4(ih) = ((((((((((((((((w1(ih) * tabjch4(jx_0, jy_0, jz_0, jo_0)) + (w2(ih) * tabjch4(jxp1_0, jy_0, jz_0, jo_0))) + (w3(ih) * tabjch4(jxp1_0, jyp1_0, jz_0, jo_0))) + (w4(ih) * tabjch4(jx_0, jyp1_0, jz_0, jo_0))) + (w5(ih) * tabjch4(jx_0, jy_0, jzp1_0, jo_0))) + (w6(ih) * tabjch4(jxp1_0, jy_0, jzp1_0, jo_0))) + (w7(ih) * tabjch4(jxp1_0, jyp1_0, jzp1_0, jo_0))) + (w8(ih) * tabjch4(jx_0, jyp1_0, jzp1_0, jo_0))) + (w9(ih) * tabjch4(jx_0, jy_0, jz_0, jop1_0))) + (w10(ih) * tabjch4(jxp1_0, jy_0, jz_0, jop1_0))) + (w11(ih) * tabjch4(jxp1_0, jyp1_0, jz_0, jop1_0))) + (w12(ih) * tabjch4(jx_0, jyp1_0, jz_0, jop1_0))) + (w13(ih) * tabjch4(jx_0, jy_0, jzp1_0, jop1_0))) + (w14(ih) * tabjch4(jxp1_0, jy_0, jzp1_0, jop1_0))) + (w15(ih) * tabjch4(jxp1_0, jyp1_0, jzp1_0, jop1_0))) + (w16(ih) * tabjch4(jx_0, jyp1_0, jzp1_0, jop1_0)));
    } else {
      ajbrno3(ih) = 0.0;
      ajhobr(ih) = 0.0;
      ajoclo(ih) = 0.0;
      ajc2oa(ih) = 0.0;
      ajc2ob(ih) = 0.0;
      ajmhp(ih) = 0.0;
      ajch3cl(ih) = 0.0;
      ajmcfm(ih) = 0.0;
      ajf11(ih) = 0.0;
      ajf12(ih) = 0.0;
      ajf22(ih) = 0.0;
      ajf113(ih) = 0.0;
      ajccl4(ih) = 0.0;
      ajch3br(ih) = 0.0;
      ajf12b1(ih) = 0.0;
      ajf13b1(ih) = 0.0;
      ajcof2(ih) = 0.0;
      ajcofcl(ih) = 0.0;
      ajch4(ih) = 0.0;
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
