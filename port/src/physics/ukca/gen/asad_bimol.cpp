// asad_bimol (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_bimol.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"
#include "physics/ukca/gen/asad_findreaction.hpp"

namespace lfric::physics::uk {

// asad_bimol (asad_bimol.f90 lines 89-545)
void asad_bimol(int n_points, lg* stratflag_opt_p) {
  using asad_mod::t;
  using asad_mod::t300;
  using asad_mod::specf;
  using asad_mod::spb;
  using asad_mod::ab;
  using asad_mod::rk;
  using asad_mod::tnd;
  using asad_mod::p;
  using asad_mod::wp;
  using asad_mod::f;
  using asad_mod::peps;
  using asad_mod::nbrkx;
  using asad_mod::jpspb;
  using asad_mod::jpcspf;
  using asad_mod::jpbk;
  using ukca_config_specification_mod::ukca_config;
  V1<lg> stratflag_opt{stratflag_opt_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const int i_chem_version_117 = 117;
  const int i_chem_version_121 = 121;
  const std::string routinename = "ASAD_BIMOL";
  static int iohco = 0;
  static int iohhno3 = 0;
  static int iho2 = 0;
  static int iohc3h8a = 0;
  static int iohc3h8b = 0;
  static int imeoomeooa = 0;
  static int imeoomeoob = 0;
  static int imeooro2a = 0;
  static int imeooro2b = 0;
  static int imeoo2a = 0;
  static int imeoo2b = 0;
  static int imeooho2a = 0;
  static int imeooho2b = 0;
  static int idmsoh = 0;
  static int iso3h2o = 0;
  static int ics2oh = 0;
  static int ih2o = 0;
  static int iho2no = 0;
  static int in2o5_h2o = 0;
  [[maybe_unused]] int jtr = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] A1<double> z1;
  [[maybe_unused]] A1<double> z3;
  [[maybe_unused]] A1<double> z4;
  [[maybe_unused]] A1<double> z5;
  [[maybe_unused]] A1<double> z6;
  [[maybe_unused]] A1<double> alpha;
  [[maybe_unused]] A1<double> ratioa2b;
  [[maybe_unused]] A1<double> ratiob2total;
  std::string r1;
  std::string r2;
  [[maybe_unused]] A1<std::string> prods(1, jpspb, std::string());
  static lg first = true;
  static lg first_pass = true;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] A1<double> tmp(1, n_points);
  [[maybe_unused]] A1<double> tmp_out(1, n_points);
  [[maybe_unused]] A1<double> tmp1(1, n_points);
  [[maybe_unused]] A1<double> inv_t(1, n_points);
  [[maybe_unused]] A1<lg> stratflag(1, n_points);
  static int errcode = 0;
  std::string cmessage;
  z1 = A1<double>(1, n_points);
  z3 = A1<double>(1, n_points);
  z4 = A1<double>(1, n_points);
  z5 = A1<double>(1, n_points);
  z6 = A1<double>(1, n_points);
  ratioa2b = A1<double>(1, n_points);
  ratiob2total = A1<double>(1, n_points);
  for (int _i1 = z1.lb(1); _i1 <= z1.ub(1); ++_i1)
    z1(_i1) = 0.0;
  for (int _i2 = z3.lb(1); _i2 <= z3.ub(1); ++_i2)
    z3(_i2) = 0.0;
  for (int _i3 = z4.lb(1); _i3 <= z4.ub(1); ++_i3)
    z4(_i3) = 0.0;
  for (int _i4 = z5.lb(1); _i4 <= z5.ub(1); ++_i4)
    z5(_i4) = 0.0;
  for (int _i5 = z6.lb(1); _i5 <= z6.ub(1); ++_i5)
    z6(_i5) = 0.0;
  for (int _i6 = ratioa2b.lb(1); _i6 <= ratioa2b.ub(1); ++_i6)
    ratioa2b(_i6) = 0.0;
  for (int _i7 = ratiob2total.lb(1); _i7 <= ratiob2total.ub(1); ++_i7)
    ratiob2total(_i7) = 0.0;
  for (int _i8 = 1; _i8 <= n_points; ++_i8)
    stratflag(_i8) = false;
  if ((stratflag_opt_p != nullptr)) {
    for (int _i9 = 1; _i9 <= n_points; ++_i9)
      stratflag(_i9) = stratflag_opt(_i9);
  }
  for (int _i10 = 1; _i10 <= n_points; ++_i10)
    t300(_i10) = (t(_i10) / 300.0);
  oneover_v(n_points, ptr(t), ptr(inv_t));
  if (first_pass) {
    if (first) {
      first = false;
      { const int _e11 = jpcspf;
      for (jtr = 1; jtr <= _e11; ++jtr) {
        if ((fstreq(std::string(specf(jtr)), std::string("H2O       ")))) ih2o = jtr;
      } }
      r1 = "          ";
      r2 = r1;
      for (int _i12 = 1; _i12 <= jpspb; ++_i12)
        prods(_i12) = r1;
      r1 = "OH        ";
      r2 = "C3H8      ";
      prods(1) = "n-PrOO    ";
      prods(2) = "H2O       ";
      iohc3h8a = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      prods(1) = "i-PrOO    ";
      prods(2) = "H2O       ";
      iohc3h8b = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      r1 = "MeOO      ";
      r2 = "MeOO      ";
      prods(1) = "MeOH      ";
      prods(2) = "HCHO      ";
      imeoomeooa = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      prods(1) = "HO2       ";
      prods(2) = "HCHO      ";
      prods(3) = "HO2       ";
      prods(4) = "HCHO      ";
      imeoomeoob = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 4, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      r1 = "MeOO      ";
      r2 = "RO2       ";
      prods(1) = "MeOH      ";
      prods(2) = "HCHO      ";
      imeooro2a = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      prods(1) = "HO2       ";
      prods(2) = "HCHO      ";
      imeooro2b = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      if (((((imeoomeooa != 0) && (imeoomeoob != 0))) && (((imeooro2a != 0) && (imeooro2b != 0))))) {
        throw std::runtime_error("asad_bimol: lines 258-260 not ported (not run in the BOMEX reference)");
      }
      imeoo2a = std::max<int>(imeoomeooa, imeooro2a);
      imeoo2b = std::max<int>(imeoomeoob, imeooro2b);
      r1 = "HO2       ";
      r2 = "MeOO      ";
      prods(1) = "MeOOH     ";
      imeooho2a = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 1, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      prods(1) = "HCHO      ";
      imeooho2b = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 1, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      r1 = "HO2       ";
      r2 = "NO        ";
      prods(1) = "HONO2     ";
      iho2no = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 1, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      r1 = "N2O5      ";
      r2 = "H2O       ";
      prods(1) = "HONO2     ";
      prods(2) = "HONO2     ";
      in2o5_h2o = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
      if (ukca_config.l_ukca_chem_aero) {
        r1 = "DMS       ";
        r2 = "OH        ";
        prods(1) = "SO2       ";
        if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
          prods(2) = "DMSO      ";
          idmsoh = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
        } else if (ukca_config.l_ukca_strat) {
          prods(2) = "MSA       ";
          idmsoh = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
        } else if ((ukca_config.l_ukca_strattrop && ((ukca_config.i_ukca_chem_version < i_chem_version_121)))) {
          if ((ukca_config.i_ukca_chem_version >= i_chem_version_117)) {
            prods(2) = "DMSO      ";
            prods(3) = "MeOO      ";
            idmsoh = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 3, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
          } else {
            prods(2) = "MSA       ";
            idmsoh = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
          }
        } else if (ukca_config.l_ukca_tropisop) {
          prods(2) = "DMSO      ";
          prods(3) = "MeOO      ";
          idmsoh = asad_findreaction(std::string(r1), std::string(r2), ptr(prods), 3, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
        } else {
          idmsoh = 0;
        }
      } else {
        idmsoh = 0;
      }
      if (((ukca_config.l_ukca_chem_aero && (((((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be) || ukca_config.l_ukca_strat) || ((ukca_config.l_ukca_strattrop && ((ukca_config.i_ukca_chem_version < i_chem_version_121))))) || ukca_config.l_ukca_tropisop))) && ((idmsoh == 0)))) {
        throw std::runtime_error("asad_bimol: lines 340-342 not ported (not run in the BOMEX reference)");
      }
      { const int _e13 = jpbk;
      for (j = 1; j <= _e13; ++j) {
        jr = nbrkx(j);
        if (((((fstreq(std::string(spb(j, 1)), std::string("OH     "))) && (fstreq(std::string(spb(j, 2)), std::string("CO     "))))) || (((fstreq(std::string(spb(j, 1)), std::string("CO     "))) && (fstreq(std::string(spb(j, 2)), std::string("OH     "))))))) iohco = jr;
        if (((((fstreq(std::string(spb(j, 1)), std::string("OH     "))) && (fstreq(std::string(spb(j, 2)), std::string("HONO2  "))))) || (((fstreq(std::string(spb(j, 1)), std::string("HONO2  "))) && (fstreq(std::string(spb(j, 2)), std::string("OH     "))))))) iohhno3 = jr;
        if (((fstreq(std::string(spb(j, 1)), std::string("HO2    "))) && (fstreq(std::string(spb(j, 2)), std::string("HO2    "))))) iho2 = jr;
        if (((fstreq(std::string(spb(j, 1)), std::string("SO3      "))) && (fstreq(std::string(spb(j, 2)), std::string("H2O   "))))) iso3h2o = jr;
        if (((fstreq(std::string(spb(j, 1)), std::string("CS2      "))) && (fstreq(std::string(spb(j, 2)), std::string("OH    "))))) ics2oh = jr;
      } }
    }
    first_pass = false;
  }
  { const int _e14 = jpbk;
  for (j = 1; j <= _e14; ++j) {
    jr = nbrkx(j);
    if (((std::abs(ab(j, 2)) < peps) && (std::abs(ab(j, 3)) < peps))) {
      for (int _i15 = 1; _i15 <= n_points; ++_i15)
        rk(_i15, jr) = ab(j, 1);
    } else if ((std::abs(ab(j, 2)) < peps)) {
      for (int _i16 = 1; _i16 <= n_points; ++_i16)
        tmp(_i16) = (-(ab(j, 3) * inv_t(_i16)));
      exp_v(n_points, ptr(tmp), ptr(tmp_out));
      for (int _i17 = 1; _i17 <= n_points; ++_i17)
        rk(_i17, jr) = (ab(j, 1) * tmp_out(_i17));
    } else if ((std::abs(ab(j, 3)) < peps)) {
      throw std::runtime_error("asad_bimol: lines 381-382 not ported (not run in the BOMEX reference)");
    } else {
      for (int _i18 = 1; _i18 <= n_points; ++_i18)
        tmp(_i18) = (-(ab(j, 3) * inv_t(_i18)));
      exp_v(n_points, ptr(tmp), ptr(tmp_out));
      powr_v(n_points, ptr(t300), ab(j, 2), ptr(tmp1));
      for (int _i19 = 1; _i19 <= n_points; ++_i19)
        rk(_i19, jr) = ((ab(j, 1) * tmp1(_i19)) * tmp_out(_i19));
    }
  } }
  if ((iohco != 0)) {
    for (int _i18 = 1; _i18 <= n_points; ++_i18)
      rk(_i18, iohco) = (rk(_i18, iohco) * ((1.0 + (tnd(_i18) / 4.2e19))));
  }
  if ((iohhno3 != 0)) {
    for (int _i21 = 1; _i21 <= n_points; ++_i21)
      tmp(_i21) = (460.0 * inv_t(_i21));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i22 = z1.lb(1); _i22 <= z1.ub(1); ++_i22)
      z1(_i22) = (2.4e-14 * tmp_out((_i22 - (z1.lb(1)) + (1))));
    for (int _i23 = 1; _i23 <= n_points; ++_i23)
      tmp(_i23) = (1335.0 * inv_t(_i23));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i24 = z3.lb(1); _i24 <= z3.ub(1); ++_i24)
      z3(_i24) = (((6.5e-34 * tmp_out((_i24 - (z3.lb(1)) + (1))))) * tnd((_i24 - (z3.lb(1)) + (1))));
    for (int _i25 = 1; _i25 <= n_points; ++_i25)
      tmp(_i25) = (2199.0 * inv_t(_i25));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i26 = z4.lb(1); _i26 <= z4.ub(1); ++_i26)
      z4(_i26) = (2.7e-17 * tmp_out((_i26 - (z4.lb(1)) + (1))));
    for (int _i27 = 1; _i27 <= n_points; ++_i27)
      rk(_i27, iohhno3) = (z1((_i27 - (1) + (z1.lb(1)))) + (z3((_i27 - (1) + (z3.lb(1)))) / ((1.0 + (z3((_i27 - (1) + (z3.lb(1)))) / z4((_i27 - (1) + (z4.lb(1)))))))));
  }
  if (((ih2o != 0) && (iho2 != 0))) {
    for (int _i28 = 1; _i28 <= n_points; ++_i28)
      tmp(_i28) = (2200.0 * inv_t(_i28));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i29 = 1; _i29 <= n_points; ++_i29)
      rk(_i29, iho2) = (rk(_i29, iho2) * ((1.0 + ((1.4e-21 * f(_i29, ih2o)) * tmp_out(_i29)))));
  } else if (((ih2o == 0) && (iho2 != 0))) {
    for (int _i19 = 1; _i19 <= n_points; ++_i19)
      tmp(_i19) = (2200.0 * inv_t(_i19));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i20 = 1; _i20 <= n_points; ++_i20)
      rk(_i20, iho2) = (rk(_i20, iho2) * ((1.0 + (((1.4e-21 * wp(_i20)) * tnd(_i20)) * tmp_out(_i20)))));
  }
  if ((iho2no != 0)) {
    for (int _i21 = 1; _i21 <= n_points; ++_i21)
      rk(_i21, iho2no) = ((rk(_i21, iho2no) * (((((530.0 * inv_t(_i21))) + (8.53e-4 * ((1e-2 * p(_i21))))) - 1.73))) / 100.0);
  }
  if ((ukca_config.l_fix_ukca_n2o5_h2o && (in2o5_h2o > 0))) {
    for (int _i22 = 1; _i22 <= n_points; ++_i22)
      if ((stratflag(_i22))) rk(_i22, in2o5_h2o) = 0.0;
  }
  if (((ih2o != 0) && (iso3h2o != 0))) {
    for (int _i23 = 1; _i23 <= n_points; ++_i23)
      rk(_i23, iso3h2o) = (rk(_i23, iso3h2o) * f(_i23, ih2o));
  } else if (((ih2o == 0) && (iso3h2o != 0))) {
    for (int _i24 = 1; _i24 <= n_points; ++_i24)
      rk(_i24, iso3h2o) = ((rk(_i24, iso3h2o) * wp(_i24)) * tnd(_i24));
  }
  if ((ics2oh != 0)) {
    for (int _i34 = 1; _i34 <= n_points; ++_i34)
      tmp(_i34) = (3400.0 * inv_t(_i34));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i35 = z6.lb(1); _i35 <= z6.ub(1); ++_i35)
      z6(_i35) = (1.81e-3 * tmp_out((_i35 - (z6.lb(1)) + (1))));
    for (int _i36 = 1; _i36 <= n_points; ++_i36)
      rk(_i36, ics2oh) = (rk(_i36, ics2oh) / ((t(_i36) + z6((_i36 - (1) + (z6.lb(1)))))));
  }
  if ((idmsoh != 0)) {
    alpha = A1<double>(1, n_points);
    for (int _i25 = 1; _i25 <= n_points; ++_i25)
      tmp(_i25) = (7460.0 * inv_t(_i25));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i26 = alpha.lb(1); _i26 <= alpha.ub(1); ++_i26)
      alpha(_i26) = ((1.106e-31 * tmp_out((_i26 - (alpha.lb(1)) + (1)))) * tnd((_i26 - (alpha.lb(1)) + (1))));
    for (int _i27 = 1; _i27 <= n_points; ++_i27)
      rk(_i27, idmsoh) = ((rk(_i27, idmsoh) * alpha((_i27 - (1) + (alpha.lb(1))))) / ((1.0 + alpha((_i27 - (1) + (alpha.lb(1)))))));
  }
  if (((iohc3h8a != 0) && (iohc3h8b != 0))) {
    for (int _i40 = 1; _i40 <= n_points; ++_i40)
      tmp(_i40) = (-(816.0 * inv_t(_i40)));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    powr_v(n_points, ptr(t), (*cm_tmp(((-0.64)))), ptr(tmp1));
    for (int _i41 = 1; _i41 <= n_points; ++_i41)
      ratioa2b(_i41) = ((226.0 * tmp1(_i41)) * tmp_out(_i41));
    for (int _i42 = 1; _i42 <= n_points; ++_i42)
      rk(_i42, iohc3h8a) = (rk(_i42, iohc3h8a) * ((ratioa2b(_i42) / ((ratioa2b(_i42) + 1.0)))));
    for (int _i43 = 1; _i43 <= n_points; ++_i43)
      rk(_i43, iohc3h8b) = (rk(_i43, iohc3h8b) / ((ratioa2b(_i43) + 1.0)));
  }
  if (((((imeoo2a != 0) && (imeoo2b != 0))) && ((!ukca_config.l_ukca_cristrat)))) {
    for (int _i44 = 1; _i44 <= n_points; ++_i44)
      tmp(_i44) = (1300.0 * inv_t(_i44));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i45 = 1; _i45 <= n_points; ++_i45)
      ratiob2total(_i45) = (1.0 / ((1.0 + (tmp_out(_i45) / 33.0))));
    for (int _i46 = 1; _i46 <= n_points; ++_i46)
      rk(_i46, imeoo2a) = (rk(_i46, imeoo2a) * ((1.0 - ratiob2total(_i46))));
    for (int _i47 = 1; _i47 <= n_points; ++_i47)
      rk(_i47, imeoo2b) = (rk(_i47, imeoo2b) * (ratiob2total(_i47)));
  }
  if (((imeooho2a != 0) && (imeooho2b != 0))) {
    for (int _i48 = 1; _i48 <= n_points; ++_i48)
      tmp(_i48) = (-(1160.0 * inv_t(_i48)));
    exp_v(n_points, ptr(tmp), ptr(tmp_out));
    for (int _i49 = 1; _i49 <= n_points; ++_i49)
      ratiob2total(_i49) = (1.0 / ((1.0 + (498.0 * tmp_out(_i49)))));
    for (int _i50 = 1; _i50 <= n_points; ++_i50)
      rk(_i50, imeooho2a) = (rk(_i50, imeooho2a) * ((1.0 - ratiob2total(_i50))));
    for (int _i51 = 1; _i51 <= n_points; ++_i51)
      rk(_i51, imeooho2b) = (rk(_i51, imeooho2b) * (ratiob2total(_i51)));
  }
  if (z1.allocated()) z1 = decltype(z1)();
  if (z3.allocated()) z3 = decltype(z3)();
  if (z4.allocated()) z4 = decltype(z4)();
  if (z5.allocated()) z5 = decltype(z5)();
  if (z6.allocated()) z6 = decltype(z6)();
  if (ratioa2b.allocated()) ratioa2b = decltype(ratioa2b)();
  if (ratiob2total.allocated()) ratiob2total = decltype(ratiob2total)();
  if (alpha.allocated()) alpha = decltype(alpha)();
  return;
}

}  // namespace lfric::physics::uk
