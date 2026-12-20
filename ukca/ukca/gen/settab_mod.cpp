// settab_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/settab_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/photol_constants_mod.hpp"
#include "physics/ukca/modules/ukca_parpho_mod.hpp"
#include "physics/ukca/gen/isrchfgt_mod.hpp"
#include "physics/ukca/gen/cso2o3_mod.hpp"
#include "physics/ukca/gen/ei2_mod.hpp"
#include "physics/ukca/gen/ei3_mod.hpp"
#include "physics/ukca/gen/invert_mod.hpp"

namespace lfric::physics::uk {

// settab (settab_mod.f90 lines 47-739)
void settab(double* alt_p, double* altc_p, double* do2c_p, double* do3c_p, double* tempc_p, double* drsc_p, double* tabs_p, double* tabang_p, double albedo, lg lscat, double* tspo2_p, double* scs_p, double* ao2_p, double* ao2sr_p, double* ao3_p, double* dalt_p) {
  const auto& planet_radius = photol_constants_mod::const_planet_radius;
  using ukca_parpho_mod::jplevp1;
  using ukca_parpho_mod::jplev;
  using ukca_parpho_mod::jpchi;
  using ukca_parpho_mod::jps90;
  using ukca_parpho_mod::jpchin;
  using ukca_parpho_mod::jpwav;
  using ukca_parpho_mod::jplo;
  using ukca_parpho_mod::jphi;
  V1<double> alt{alt_p, 1};
  V1<double> altc{altc_p, 1};
  V1<double> do2c{do2c_p, 1};
  V1<double> do3c{do3c_p, 1};
  V1<double> tempc{tempc_p, 1};
  V1<double> drsc{drsc_p, 1};
  V3<double> tabs{tabs_p, 1, (jplev), 1, (jpchi), 1, (jpwav)};
  V1<double> tabang{tabang_p, 1};
  V2<double> tspo2{tspo2_p, 1, (jplev), 1, (jpchi)};
  V1<double> scs{scs_p, 1};
  V1<double> ao2{ao2_p, 1};
  V1<double> ao2sr{ao2sr_p, 1};
  V1<double> ao3{ao3_p, 1};
  V1<double> dalt{dalt_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SETTAB";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jc = uninit_value<int>();
  [[maybe_unused]] int jci = uninit_value<int>();
  [[maybe_unused]] int jk = uninit_value<int>();
  [[maybe_unused]] int jn = uninit_value<int>();
  [[maybe_unused]] int jt = uninit_value<int>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double re = uninit_value<double>();
  [[maybe_unused]] double alpha = uninit_value<double>();
  [[maybe_unused]] double alta = uninit_value<double>();
  [[maybe_unused]] double altacm = uninit_value<double>();
  [[maybe_unused]] double altcur = uninit_value<double>();
  [[maybe_unused]] double altb = uninit_value<double>();
  [[maybe_unused]] double altbcm = uninit_value<double>();
  [[maybe_unused]] double alt90 = uninit_value<double>();
  [[maybe_unused]] double arg = uninit_value<double>();
  [[maybe_unused]] double beta = uninit_value<double>();
  [[maybe_unused]] double spl = uninit_value<double>();
  [[maybe_unused]] double spl2 = uninit_value<double>();
  [[maybe_unused]] double tauk = uninit_value<double>();
  [[maybe_unused]] double taun = uninit_value<double>();
  [[maybe_unused]] double tauv = uninit_value<double>();
  [[maybe_unused]] double teak = uninit_value<double>();
  [[maybe_unused]] double tean = uninit_value<double>();
  [[maybe_unused]] double teav = uninit_value<double>();
  [[maybe_unused]] double twoamu = uninit_value<double>();
  [[maybe_unused]] double teanp = uninit_value<double>();
  [[maybe_unused]] double taunp = uninit_value<double>();
  [[maybe_unused]] A2<int> ijt(1, jps90, 1, jplev);
  [[maybe_unused]] A1<int> indx(1, jplev);
  [[maybe_unused]] A3<double> tablen(1, jplev, 1, jplev, 1, jpchin);
  [[maybe_unused]] A2<double> deptha(1, jplev, 1, jpchi);
  [[maybe_unused]] A2<double> depths(1, jplev, 1, jpchi);
  [[maybe_unused]] A3<double> tablenoa(1, jplev, 1, jplev, 1, jps90);
  [[maybe_unused]] A3<double> tablenob(1, jplev, 1, jplev, 1, jps90);
  [[maybe_unused]] A1<double> teac(1, jplevp1);
  [[maybe_unused]] A1<double> tauc(1, jplevp1);
  [[maybe_unused]] A1<double> jac(1, jplev);
  [[maybe_unused]] A1<double> tea(1, jplevp1);
  [[maybe_unused]] A1<double> tau(1, jplevp1);
  [[maybe_unused]] A3<double> tabs0(1, jplev, 1, jpchi, 1, jpwav);
  [[maybe_unused]] A2<double> b(1, jplev, 1, jplev);
  [[maybe_unused]] A2<double> binv(1, jplev, 1, jplev);
  [[maybe_unused]] A2<double> bcopy(1, jplev, 1, jplev);
  [[maybe_unused]] A2<double> a(1, jplev, 1, jplev);
  [[maybe_unused]] A2<double> delta(1, jplev, 1, jplev);
  [[maybe_unused]] double tmp1 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  re = (planet_radius / 1.0e3);
  { const int _e1 = jpchin;
  for (jc = 1; jc <= _e1; ++jc) {
    { const int _e2 = jplev;
    for (i = 1; i <= _e2; ++i) {
      alpha = tabang(jc);
      { const int _e3 = jplev;
      for (j = i; j <= _e3; ++j) {
        if ((j == i)) {
          alta = altc(j);
        } else {
          alta = alt(j);
        }
        altb = alt((j + 1));
        beta = std::asin(((((alta + re)) * std::sin(alpha)) / ((altb + re))));
        altacm = (((alta + re)) * 1.0e5);
        altbcm = (((altb + re)) * 1.0e5);
        spl2 = (((altacm * altacm) + (altbcm * altbcm)) - (((2.0 * altacm) * altbcm) * std::cos((alpha - beta))));
        spl = std::sqrt(fmax2(0.0, spl2));
        tablen(i, j, jc) = spl;
        alpha = beta;
      } }
    } }
  } }
  { const int _e4 = jpchi;
  for (jc = (jpchin + 1); jc <= _e4; ++jc) {
    jci = (jc - jpchin);
    { const int _e5 = jplev;
    for (j = 1; j <= _e5; ++j) {
      alt90 = ((((altc(j) + re)) * std::sin(tabang(jc))) - re);
      jt = (isrchfgt(jplevp1, ptr(alt), alt90) - 1);
      ijt(jci, j) = jt;
    } }
  } }
  { const int _e6 = jpchi;
  for (jc = (jpchin + 1); jc <= _e6; ++jc) {
    jci = (jc - jpchin);
    { const int _e7 = jplev;
    for (j = 1; j <= _e7; ++j) {
      spl = 0.0;
      { const int _e8 = jplev;
      for (i = 1; i <= _e8; ++i) {
        tablenoa(i, j, jci) = 0.0;
        tablenob(i, j, jci) = 0.0;
      } }
      jt = ijt(jci, j);
      if (((jt > 0) && (j >= jt))) {
        if ((j >= (jt + 1))) {
          alt90 = (((altc(j) + re)) * std::sin(tabang(jc)));
          altcur = (alt((jt + 1)) + re);
          alpha = std::asin((alt90 / altcur));
          { const int _e9 = (j - 1);
          for (i = (jt + 1); i <= _e9; ++i) {
            alta = alt(i);
            altb = alt((i + 1));
            beta = std::asin(((((alta + re)) * std::sin(alpha)) / ((altb + re))));
            altacm = (((alta + re)) * 1.0e5);
            altbcm = (((altb + re)) * 1.0e5);
            spl2 = (((altacm * altacm) + (altbcm * altbcm)) - (((2.0 * altacm) * altbcm) * std::cos((alpha - beta))));
            spl = std::sqrt(fmax2(0.0, spl2));
            tablenoa(i, j, jci) = spl;
            alpha = beta;
          } }
        }
        if ((j >= (jt + 1))) {
          alt90 = (((altc(j) + re)) * std::sin(tabang(jc)));
          altcur = (alt((jt + 1)) + re);
          spl = (2.0e5 * std::sqrt(((altcur * altcur) - (alt90 * alt90))));
        } else if ((j == jt)) {
          alt90 = (((altc(j) + re)) * std::sin(tabang(jc)));
          altcur = (alt((jt + 1)) + re);
          spl = (1.0e5 * std::sqrt(((altcur * altcur) - (alt90 * alt90))));
          altcur = (altc(j) + re);
          spl = (spl + (1.0e5 * std::sqrt(((altcur * altcur) - (alt90 * alt90)))));
        }
        tablenoa(jt, j, jci) = spl;
        alpha = std::asin((alt90 / altcur));
        { const int _e10 = jplev;
        for (i = (jt + 1); i <= _e10; ++i) {
          alta = alt(i);
          altb = alt((i + 1));
          beta = std::asin(((((alta + re)) * std::sin(alpha)) / ((altb + re))));
          altacm = (((alta + re)) * 1.0e5);
          altbcm = (((altb + re)) * 1.0e5);
          spl2 = (((altacm * altacm) + (altbcm * altbcm)) - (((2.0 * altacm) * altbcm) * std::cos((alpha - beta))));
          spl = std::sqrt(fmax2(0.0, spl2));
          tablenob(i, j, jci) = spl;
          alpha = beta;
        } }
      }
    } }
  } }
  { const int _e11 = jpchin;
  for (jc = 1; jc <= _e11; ++jc) {
    { const int _e12 = jplev;
    for (i = 1; i <= _e12; ++i) {
      tspo2(i, jc) = 0.0;
      { const int _e13 = jplev;
      for (j = i; j <= _e13; ++j) {
        tspo2(i, jc) = (tspo2(i, jc) + (tablen(i, j, jc) * do2c(j)));
      } }
    } }
  } }
  { const int _e14 = jpchi;
  for (jc = (jpchin + 1); jc <= _e14; ++jc) {
    jci = (jc - jpchin);
    { const int _e15 = jplev;
    for (j = 1; j <= _e15; ++j) {
      tspo2(j, jc) = 1.0e10;
      jt = ijt(jci, j);
      if (((jt > 0) && (j >= jt))) {
        { const int _e16 = (j - 1);
        for (i = (jt + 1); i <= _e16; ++i) {
          tspo2(j, jc) = (tspo2(j, jc) + (tablenoa(i, j, jci) * do2c(i)));
        } }
        tspo2(j, jc) = (tspo2(j, jc) + (tablenoa(jt, j, jci) * do2c(jt)));
        { const int _e17 = jplev;
        for (i = (jt + 1); i <= _e17; ++i) {
          tspo2(j, jc) = (tspo2(j, jc) + (tablenob(i, j, jci) * do2c(i)));
        } }
      }
    } }
  } }
  { const int _e18 = jphi;
  for (jw = jplo; jw <= _e18; ++jw) {
    { const int _e19 = jpchin;
    for (jc = 1; jc <= _e19; ++jc) {
      { const int _e20 = jplev;
      for (i = 1; i <= _e20; ++i) {
        deptha(i, jc) = 0.0;
        depths(i, jc) = 0.0;
      } }
    } }
    { const int _e21 = jpchin;
    for (jc = 1; jc <= _e21; ++jc) {
      { const int _e22 = jplev;
      for (j = 1; j <= _e22; ++j) {
        cso2o3(ptr(ao2sr), ptr(ao3), tempc(j), tspo2(j, jc), jw, jpwav);
        tmp1 = (((do3c(j) * ao3(jw)) + (do2c(j) * ((ao2(jw) + ao2sr(jw))))));
        { const int _e23 = j;
        for (i = 1; i <= _e23; ++i) {
          deptha(i, jc) = (deptha(i, jc) + (tablen(i, j, jc) * tmp1));
          depths(i, jc) = (depths(i, jc) + ((tablen(i, j, jc) * drsc(j)) * scs(jw)));
        } }
      } }
    } }
    { const int _e24 = jpchi;
    for (jc = (jpchin + 1); jc <= _e24; ++jc) {
      jci = (jc - jpchin);
      { const int _e25 = jplev;
      for (j = 1; j <= _e25; ++j) {
        deptha(j, jc) = 0.0;
        depths(j, jc) = 0.0;
        jt = ijt(jci, j);
        if (((jt > 0) && (j >= jt))) {
          { const int _e26 = (j - 1);
          for (i = (jt + 1); i <= _e26; ++i) {
            cso2o3(ptr(ao2sr), ptr(ao3), tempc(i), tspo2(i, jc), jw, jpwav);
            deptha(j, jc) = (deptha(j, jc) + (tablenoa(i, j, jci) * (((do3c(i) * ao3(jw)) + (do2c(i) * ((ao2(jw) + ao2sr(jw))))))));
            depths(j, jc) = (depths(j, jc) + ((tablenoa(i, j, jci) * drsc(i)) * scs(jw)));
          } }
          cso2o3(ptr(ao2sr), ptr(ao3), tempc(jt), tspo2(jt, jc), jw, jpwav);
          deptha(j, jc) = (deptha(j, jc) + (tablenoa(jt, j, jci) * (((do3c(jt) * ao3(jw)) + (do2c(jt) * ((ao2(jw) + ao2sr(jw))))))));
          depths(j, jc) = (depths(j, jc) + ((tablenoa(jt, j, jci) * drsc(jt)) * scs(jw)));
          { const int _e27 = jplev;
          for (i = (jt + 1); i <= _e27; ++i) {
            cso2o3(ptr(ao2sr), ptr(ao3), tempc(i), tspo2(i, jc), jw, jpwav);
            deptha(j, jc) = (deptha(j, jc) + (tablenob(i, j, jci) * (((do3c(i) * ao3(jw)) + (do2c(i) * ((ao2(jw) + ao2sr(jw))))))));
            depths(j, jc) = (depths(j, jc) + ((tablenob(i, j, jci) * drsc(i)) * scs(jw)));
          } }
        }
      } }
    } }
    { const int _e28 = jplev;
    for (j = 1; j <= _e28; ++j) {
      teac(j) = deptha(j, 1);
      tauc(j) = depths(j, 1);
    } }
    teac(jplevp1) = 0.0;
    tauc(jplevp1) = 0.0;
    tauv = 0.0;
    teav = 0.0;
    { const int _e29 = jplev;
    for (j = 1; j <= _e29; ++j) {
      cso2o3(ptr(ao2sr), ptr(ao3), tempc(j), tspo2(j, 1), jw, jpwav);
      tauv = (tauv + (((dalt(j) * 1.0e5) * drsc(j)) * scs(jw)));
      teav = (teav + ((dalt(j) * 1.0e5) * (((do3c(j) * ao3(jw)) + (do2c(j) * ((ao2(jw) + ao2sr(jw))))))));
    } }
    tau(1) = tauv;
    tea(1) = teav;
    tau(jplevp1) = 0.0;
    tea(jplevp1) = 0.0;
    { const int _e30 = 2; const int _s31 = (-1);
    for (j = jplev; _s31 > 0 ? j <= _e30 : j >= _e30; j += _s31) {
      cso2o3(ptr(ao2sr), ptr(ao3), tempc(j), tspo2(j, 1), jw, jpwav);
      tea(j) = (tea((j + 1)) + ((dalt(j) * 1.0e5) * (((do3c(j) * ao3(jw)) + (do2c(j) * ((ao2(jw) + ao2sr(jw))))))));
      tau(j) = (tau((j + 1)) + (((dalt(j) * 1.0e5) * drsc(j)) * scs(jw)));
    } }
    { const int _e32 = jplev;
    for (i = 1; i <= _e32; ++i) {
      cso2o3(ptr(ao2sr), ptr(ao3), tempc(i), tspo2(i, 1), jw, jpwav);
      jac(i) = (1.0 / ((1.0 + ((((do3c(i) * ao3(jw)) + (do2c(i) * ((ao2(jw) + ao2sr(jw)))))) / ((drsc(i) * scs(jw)))))));
    } }
    { const int _e33 = jpchi;
    for (jc = 1; jc <= _e33; ++jc) {
      if ((jc <= jpchin)) {
        arg = (deptha(1, jc) + depths(1, jc));
        twoamu = (((2.0 * albedo) * std::cos(tabang(jc))) * std::exp((-arg)));
      } else {
        twoamu = 0.0;
      }
      { const int _e34 = jplev;
      for (jk = 1; jk <= _e34; ++jk) {
        arg = (deptha(jk, jc) + depths(jk, jc));
        tabs0(jk, jc, jw) = std::exp((-arg));
        if ((albedo > 0.0)) {
          teak = teac(jk);
          tauk = tauc(jk);
          tabs0(jk, jc, jw) = (tabs0(jk, jc, jw) + (twoamu * ei2(fmax2(0.0, (((tauv - tauk) + teav) - teak)))));
        }
      } }
    } }
    if (lscat) {
      { const int _e35 = jplev;
      for (jn = 1; jn <= _e35; ++jn) {
        { const int _e36 = jplev;
        for (jk = 1; jk <= _e36; ++jk) {
          delta(jn, jk) = 0.0;
        } }
      } }
      { const int _e37 = jplev;
      for (jk = 1; jk <= _e37; ++jk) {
        delta(jk, jk) = 1.0;
      } }
      { const int _e38 = jplev;
      for (jn = 1; jn <= _e38; ++jn) {
        tean = tea(jn);
        taun = tau(jn);
        teanp = tea((jn + 1));
        taunp = tau((jn + 1));
        { const int _e39 = jplev;
        for (jk = 1; jk <= _e39; ++jk) {
          teak = teac(jk);
          tauk = tauc(jk);
          if ((jn != jk)) {
            a(jn, jk) = ((0.5 * std::abs((ei2((std::abs((tauk - taun)) + std::abs((teak - tean)))) - ei2((std::abs((tauk - taunp)) + std::abs((teak - teanp))))))) * jac(jn));
          } else {
            a(jn, jk) = ((0.5 * (((2.0 - ei2((std::abs((tauk - taun)) + std::abs((teak - tean))))) - ei2((std::abs((tauk - taunp)) + std::abs((teak - teanp))))))) * jac(jn));
          }
          if ((albedo > 0.0)) a(jn, jk) = (a(jn, jk) + (((albedo * ei2(fmax2(0.0, (((tauv - tauk) + teav) - teak)))) * std::abs((ei3(fmax2(0.0, (((tauv - taun) + teav) - tean))) - ei3(fmax2(0.0, (((tauv - taunp) + teav) - teanp)))))) * jac(jn)));
          b(jn, jk) = (delta(jn, jk) - a(jn, jk));
        } }
      } }
      invert(ptr(b), ptr(binv), ptr(bcopy), ptr(indx), jplev);
      { const int _e40 = jpchi;
      for (jc = (jpchin + 1); jc <= _e40; ++jc) {
        jci = (jc - jpchin);
        { const int _e41 = jplev;
        for (j = 1; j <= _e41; ++j) {
          jt = ijt(jci, j);
          if ((jt <= 0)) tabs0(j, jc, jw) = 0.0;
        } }
      } }
      { const int _e42 = jpchi;
      for (jc = 1; jc <= _e42; ++jc) {
        { const int _e43 = jplev;
        for (jn = 1; jn <= _e43; ++jn) {
          tabs(jn, jc, jw) = 0.0;
          { const int _e44 = jplev;
          for (jk = 1; jk <= _e44; ++jk) {
            tabs(jn, jc, jw) = (tabs(jn, jc, jw) + (tabs0(jk, jc, jw) * binv(jk, jn)));
          } }
        } }
      } }
      { const int _e45 = jpchi;
      for (jc = (jpchin + 1); jc <= _e45; ++jc) {
        jci = (jc - jpchin);
        { const int _e46 = jplev;
        for (j = 1; j <= _e46; ++j) {
          jt = ijt(jci, j);
          if ((jt <= 0)) tabs(j, jc, jw) = 0.0;
        } }
      } }
      { const int _e47 = jpchi;
      for (jc = 1; jc <= _e47; ++jc) {
        { const int _e48 = jplev;
        for (j = 1; j <= _e48; ++j) {
          tabs(j, jc, jw) = fmax2(0.0, tabs(j, jc, jw));
        } }
      } }
    } else {
      { const int _e49 = jpchi;
      for (jc = 1; jc <= _e49; ++jc) {
        { const int _e50 = jplev;
        for (jn = 1; jn <= _e50; ++jn) {
          tabs(jn, jc, jw) = tabs0(jn, jc, jw);
        } }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
