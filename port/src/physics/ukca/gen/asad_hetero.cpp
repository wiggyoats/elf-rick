// asad_hetero (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_hetero.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_chem_offline.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/gen/asad_findreaction.hpp"
#include "physics/ukca/gen/ukca_fdiss.hpp"
#include "physics/ukca/gen/ukca_fdiss_constant_mod.hpp"

namespace lfric::physics::uk {

// asad_hetero (asad_hetero.f90 lines 58-352)
void asad_hetero(int n_points, double* cld_f_p, double* cld_l_p, double* rc_het_p, double* h_plus_1d_arr_p) {
  using asad_mod::t;
  using asad_mod::p;
  using asad_mod::tnd;
  using asad_mod::rk;
  using asad_mod::ih_o3;
  using asad_mod::ih_h2o2;
  using asad_mod::ih_so2;
  using asad_mod::ih_hno3;
  using asad_mod::ihso3_h2o2;
  using asad_mod::iho2_h;
  using asad_mod::in2o5_h;
  using asad_mod::iso3_o3;
  using asad_mod::ihso3_o3;
  using asad_mod::ih2o2_oh;
  using asad_mod::ihno3_oh;
  using asad_mod::spb;
  using asad_mod::sph;
  using asad_mod::nbrkx;
  using asad_mod::nhrkx;
  using asad_mod::jpspb;
  using asad_mod::jpsph;
  using asad_mod::jpeq;
  using asad_mod::ih_o3_const;
  using asad_mod::jpbk;
  using asad_mod::jphk;
  using asad_mod::jpdw;
  using ukca_config_specification_mod::ukca_config;
  using ukca_chem_offline::nwet_constant;
  using ukca_config_constants_mod::rho_water;
  using ukca_config_constants_mod::avogadro;
  using ukca_constants::m_air;
  V1<double> cld_f{cld_f_p, 1};
  V1<double> cld_l{cld_l_p, 1};
  V2<double> rc_het{rc_het_p, 1, (n_points), 1, (2)};
  V1<double> h_plus_1d_arr{h_plus_1d_arr_p, 1};
  const double qcl_min = 1.0e-12;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_HETERO";
  [[maybe_unused]] A1<double> vr(1, n_points);
  [[maybe_unused]] A3<double> fdiss(1, n_points, 1, jpdw, 1, (jpeq + 1));
  [[maybe_unused]] A3<double> fdiss_constant;
  [[maybe_unused]] A1<double> fdiss_o3(1, n_points);
  static int icode = 0;
  std::string cmessage;
  [[maybe_unused]] A1<std::string> prods(1, 2, std::string());
  static lg first = true;
  static lg first_pass = true;
  [[maybe_unused]] A1<lg> todo(1, n_points);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first_pass) {
    if (first) {
      if (ukca_config.l_ukca_achem) {
        if (((((ih_o3 == 0) || (ih_h2o2 == 0)) || (ih_so2 == 0)) || (ih_hno3 == 0))) {
          throw std::runtime_error("asad_hetero: lines 135-147 not ported (not run in the BOMEX reference)");
        }
      }
      if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
        if (((ih_h2o2 == 0) || (ih_so2 == 0))) {
          cmessage = (std::string((std::string(" Indices for Aqueous chemistry uninitialised") + std::string(" - H2O2, and SO2, must be made "))) + std::string(" soluble species in chch_defs array"));
          icode = 1;
        }
        if ((icode != 0)) {
          throw std::runtime_error("asad_hetero: lines 161-165 not ported (not run in the BOMEX reference)");
        }
      }
      if ((ukca_config.l_ukca_trophet && (!ukca_config.l_ukca_mode))) {
        throw std::runtime_error("asad_hetero: lines 170-173 not ported (not run in the BOMEX reference)");
      }
      ihso3_h2o2 = 0;
      iso3_o3 = 0;
      ihso3_o3 = 0;
      ih2o2_oh = 0;
      ihno3_oh = 0;
      in2o5_h = 0;
      iho2_h = 0;
      if ((ukca_config.l_ukca_nr_aqchem || ukca_config.l_ukca_offline_be)) {
        prods((1 + 0)) = "NULL0     ";
        prods((1 + 1)) = "          ";
        ihso3_h2o2 = asad_findreaction(std::string("SO2       "), std::string("H2O2      "), ptr(prods), 2, ptr(sph), ptr(nhrkx), (jphk + 1), jpsph);
        prods((1 + 0)) = "NULL1     ";
        prods((1 + 1)) = "          ";
        ihso3_o3 = asad_findreaction(std::string("SO2       "), std::string("O3        "), ptr(prods), 2, ptr(sph), ptr(nhrkx), (jphk + 1), jpsph);
        prods((1 + 0)) = "NULL2     ";
        prods((1 + 1)) = "          ";
        iso3_o3 = asad_findreaction(std::string("SO2       "), std::string("O3        "), ptr(prods), 2, ptr(sph), ptr(nhrkx), (jphk + 1), jpsph);
        if ((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) {
          prods((1 + 0)) = "H2O       ";
          prods((1 + 1)) = "          ";
        } else {
          prods((1 + 0)) = "H2O       ";
          prods((1 + 1)) = "HO2       ";
        }
        ih2o2_oh = asad_findreaction(std::string("H2O2      "), std::string("OH        "), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
        prods((1 + 0)) = "H2O       ";
        prods((1 + 1)) = "NO3       ";
        ihno3_oh = asad_findreaction(std::string("HONO2     "), std::string("OH        "), ptr(prods), 2, ptr(spb), ptr(nbrkx), (jpbk + 1), jpspb);
        icode = 0;
        if (((((ihso3_h2o2 == 0) || (iso3_o3 == 0)) || (ih2o2_oh == 0)) || (ihso3_o3 == 0))) {
          throw std::runtime_error("asad_hetero: lines 212-220 not ported (not run in the BOMEX reference)");
        }
        if ((ukca_config.l_ukca_achem && (ihno3_oh == 0))) {
          throw std::runtime_error("asad_hetero: lines 223-225 not ported (not run in the BOMEX reference)");
        }
        if ((icode > 0)) {
          throw std::runtime_error("asad_hetero: lines 228-230 not ported (not run in the BOMEX reference)");
        }
      }
      if (ukca_config.l_ukca_trophet) {
        throw std::runtime_error("asad_hetero: lines 236-252 not ported (not run in the BOMEX reference)");
      }
      first = false;
    }
  }
  if ((((ukca_config.l_ukca_nr_aqchem || ukca_config.l_ukca_offline_be)) && [&]() { for (int _i7 = 1; _i7 <= n_points; ++_i7) if ((cld_l(_i7) > qcl_min)) return true; return false; }())) {
    ukca_fdiss(n_points, qcl_min, ptr(t), ptr(p), ptr(cld_l), ptr(fdiss), ptr(h_plus_1d_arr));
    for (int _i8 = 1; _i8 <= n_points; ++_i8)
      todo(_i8) = (cld_l(_i8) > qcl_min);
  } else {
    for (int _i11 = 1; _i11 <= (jpeq + 1); ++_i11)
      for (int _i10 = 1; _i10 <= jpdw; ++_i10)
        for (int _i9 = 1; _i9 <= n_points; ++_i9)
          fdiss(_i9, _i10, _i11) = 0.0;
    for (int _i12 = 1; _i12 <= n_points; ++_i12)
      todo(_i12) = false;
  }
  if ([&]() { for (int _i13 = 1; _i13 <= n_points; ++_i13) if ((cld_l(_i13) > qcl_min)) return true; return false; }()) {
    if ((((ukca_config.l_ukca_offline || ukca_config.l_ukca_offline_be)) && (nwet_constant > 0))) {
      fdiss_constant = A3<double>(1, n_points, 1, nwet_constant, 1, (jpeq + 1));
      ukca_fdiss_constant(n_points, qcl_min, ptr(t), ptr(p), ptr(cld_l), ptr(fdiss_constant), ptr(h_plus_1d_arr));
      for (int _i14 = 1; _i14 <= n_points; ++_i14)
        fdiss_o3(_i14) = fdiss_constant((_i14 - (1) + (fdiss_constant.lb(1))), ih_o3_const, 1);
      fdiss_constant = decltype(fdiss_constant)();
    } else {
      for (int _i15 = 1; _i15 <= n_points; ++_i15)
        fdiss_o3(_i15) = fdiss(_i15, ih_o3, 1);
    }
  }
  if ((ukca_config.l_ukca_nr_aqchem || ukca_config.l_ukca_offline_be)) {
    for (int _i16 = 1; _i16 <= n_points; ++_i16)
      if ((todo(_i16))) vr(_i16) = ((((cld_l(_i16) * tnd((_i16 - (1) + (tnd.lb(1))))) * m_air) * ((1e6 / avogadro))) / rho_water);
    for (int _i17 = rk.lb(1); _i17 <= rk.ub(1); ++_i17)
      if ((todo((_i17 - (rk.lb(1)) + (1))))) rk(_i17, ihso3_h2o2) = (((((((2.1295e+14 * std::exp((-(4430.0 / t((_i17 - (rk.lb(1)) + (t.lb(1)))))))) * ((h_plus_1d_arr((_i17 - (rk.lb(1)) + (1))) / ((1.0 + (13.0 * h_plus_1d_arr((_i17 - (rk.lb(1)) + (1))))))))) * cld_f((_i17 - (rk.lb(1)) + (1)))) * fdiss((_i17 - (rk.lb(1)) + (1)), ih_so2, 2)) * fdiss((_i17 - (rk.lb(1)) + (1)), ih_h2o2, 1)) * 1000.0) / ((avogadro * vr((_i17 - (rk.lb(1)) + (1))))));
    for (int _i18 = rk.lb(1); _i18 <= rk.ub(1); ++_i18)
      if ((todo((_i18 - (rk.lb(1)) + (1))))) rk(_i18, ihso3_o3) = ((((((4.0113e+13 * std::exp((-(5530.0 / t((_i18 - (rk.lb(1)) + (t.lb(1)))))))) * cld_f((_i18 - (rk.lb(1)) + (1)))) * fdiss((_i18 - (rk.lb(1)) + (1)), ih_so2, 2)) * fdiss_o3((_i18 - (rk.lb(1)) + (1)))) * 1000.0) / ((avogadro * vr((_i18 - (rk.lb(1)) + (1))))));
    for (int _i19 = rk.lb(1); _i19 <= rk.ub(1); ++_i19)
      if ((todo((_i19 - (rk.lb(1)) + (1))))) rk(_i19, iso3_o3) = ((((((7.43e+16 * std::exp((-(5280.0 / t((_i19 - (rk.lb(1)) + (t.lb(1)))))))) * cld_f((_i19 - (rk.lb(1)) + (1)))) * fdiss((_i19 - (rk.lb(1)) + (1)), ih_so2, 3)) * fdiss_o3((_i19 - (rk.lb(1)) + (1)))) * 1000.0) / ((avogadro * vr((_i19 - (rk.lb(1)) + (1))))));
    for (int _i20 = rk.lb(1); _i20 <= rk.ub(1); ++_i20)
      if ((todo((_i20 - (rk.lb(1)) + (1))))) rk(_i20, ih2o2_oh) = (rk(_i20, ih2o2_oh) * ((1.0 - (((fdiss((_i20 - (rk.lb(1)) + (1)), ih_h2o2, 1) + fdiss((_i20 - (rk.lb(1)) + (1)), ih_h2o2, 2))) * cld_f((_i20 - (rk.lb(1)) + (1)))))));
    for (int _i21 = rk.lb(1); _i21 <= rk.ub(1); ++_i21)
      if (!(todo((_i21 - (rk.lb(1)) + (1))))) rk(_i21, ihso3_h2o2) = 0.0;
    for (int _i22 = rk.lb(1); _i22 <= rk.ub(1); ++_i22)
      if (!(todo((_i22 - (rk.lb(1)) + (1))))) rk(_i22, ihso3_o3) = 0.0;
    for (int _i23 = rk.lb(1); _i23 <= rk.ub(1); ++_i23)
      if (!(todo((_i23 - (rk.lb(1)) + (1))))) rk(_i23, iso3_o3) = 0.0;
  }
  if (ukca_config.l_ukca_achem) {
    for (int _i24 = rk.lb(1); _i24 <= rk.ub(1); ++_i24)
      if ((todo((_i24 - (rk.lb(1)) + (1))))) rk(_i24, ihno3_oh) = (rk(_i24, ihno3_oh) * ((1.0 - (((fdiss((_i24 - (rk.lb(1)) + (1)), ih_hno3, 1) + fdiss((_i24 - (rk.lb(1)) + (1)), ih_hno3, 2))) * cld_f((_i24 - (rk.lb(1)) + (1)))))));
  }
  if (ukca_config.l_ukca_trophet) {
    for (int _i25 = rk.lb(1); _i25 <= rk.ub(1); ++_i25)
      rk(_i25, in2o5_h) = rc_het((_i25 - (rk.lb(1)) + (1)), 1);
    for (int _i26 = rk.lb(1); _i26 <= rk.ub(1); ++_i26)
      rk(_i26, iho2_h) = rc_het((_i26 - (rk.lb(1)) + (1)), 2);
  } else {
    if ((in2o5_h > 0)) {
      for (int _i27 = rk.lb(1); _i27 <= rk.ub(1); ++_i27)
        rk(_i27, in2o5_h) = 0.0;
    }
    if ((iho2_h > 0)) {
      for (int _i28 = rk.lb(1); _i28 <= rk.ub(1); ++_i28)
        rk(_i28, iho2_h) = 0.0;
    }
  }
  return;
}

}  // namespace lfric::physics::uk
