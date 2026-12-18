// ukca_abdulrazzak_ghan (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_abdulrazzak_ghan.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/umerf_mod.hpp"
#include "physics/ukca/gen/ukca_activ_mod.hpp"

namespace lfric::physics::uk {

// ukca_abdulrazzak_ghan (ukca_abdulrazzak_ghan.f90 lines 50-686)
void ukca_abdulrazzak_ghan(int kbdim, int klev, glomap_variables_type& glomap_variables_local, double* pesw_p, double* pn_p, double* pxtm1_p, double* ptm1_p, double* papm1_p, double* pqm1_p, double* prdry_p, int nwbins, double* pwarr_p, double* pwpdf_p, double* pwbin_p, lg l_fix_ukca_hygroscopicities_local, double* psmax_p, double* pwchar_p, double* pcdncactm_p, double* pcdncact_p) {
  using ukca_mode_setup::nmodes;
  const auto& gg = planet_constants_mod::g;
  using planet_constants_mod::cp;
  using ukca_config_constants_mod::rmol;
  using ukca_config_constants_mod::rho_water;
  using ukca_config_constants_mod::lc;
  using ukca_config_constants_mod::l_ukca_constants_available;
  using ukca_constants::zerodegc;
  using ukca_constants::pi;
  using ukca_constants::mmw;
  using ukca_constants::m_air;
  using ukca_constants::zsten;
  using ukca_constants::zosm;
  using umprintmgr::ummessage;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  V2<double> pesw{pesw_p, 1, (kbdim), 1, (klev)};
  V3<double> pn{pn_p, 1, (kbdim), 1, (klev), 1, (nmodes)};
  V4<double> pxtm1{pxtm1_p, 1, (kbdim), 1, (klev), 1, (nmodes), 1, (glomap_variables_local.ncp)};
  V2<double> ptm1{ptm1_p, 1, (kbdim), 1, (klev)};
  V2<double> papm1{papm1_p, 1, (kbdim), 1, (klev)};
  V2<double> pqm1{pqm1_p, 1, (kbdim), 1, (klev)};
  V3<double> prdry{prdry_p, 1, (kbdim), 1, (klev), 1, (nmodes)};
  V3<double> pwarr{pwarr_p, 1, (kbdim), 1, (klev), 1, (nwbins)};
  V3<double> pwpdf{pwpdf_p, 1, (kbdim), 1, (klev), 1, (nwbins)};
  V3<double> pwbin{pwbin_p, 1, (kbdim), 1, (klev), 1, (nwbins)};
  V2<double> psmax{psmax_p, 1, (kbdim), 1, (klev)};
  V2<double> pwchar{pwchar_p, 1, (kbdim), 1, (klev)};
  V3<double> pcdncactm{pcdncactm_p, 1, (kbdim), 1, (klev), 1, (nmodes)};
  V2<double> pcdncact{pcdncact_p, 1, (kbdim), 1, (klev)};
  const double p0 = 101325.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_ABDULRAZZAK_GHAN";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> no_ions;
  [[maybe_unused]] V1<double> rhocomp;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] A1<double> zsigmaln(1, nmodes);
  [[maybe_unused]] int jmod = uninit_value<int>();
  [[maybe_unused]] int jcp = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int jk = uninit_value<int>();
  [[maybe_unused]] int jw = uninit_value<int>();
  [[maybe_unused]] double zmassfrac = uninit_value<double>();
  [[maybe_unused]] double zalpha = uninit_value<double>();
  [[maybe_unused]] double zeps = uninit_value<double>();
  [[maybe_unused]] double zgamma = uninit_value<double>();
  [[maybe_unused]] double zf = uninit_value<double>();
  [[maybe_unused]] double zg = uninit_value<double>();
  [[maybe_unused]] double zxi = uninit_value<double>();
  [[maybe_unused]] double zeta = uninit_value<double>();
  [[maybe_unused]] double zsum = uninit_value<double>();
  [[maybe_unused]] double zgrowth = uninit_value<double>();
  [[maybe_unused]] double zdif = uninit_value<double>();
  [[maybe_unused]] double zk = uninit_value<double>();
  [[maybe_unused]] double zka = uninit_value<double>();
  [[maybe_unused]] double zerf_ratio = uninit_value<double>();
  [[maybe_unused]] double zwpwdw = uninit_value<double>();
  [[maybe_unused]] double zpwdw = uninit_value<double>();
  [[maybe_unused]] A2<double> zsmax(1, kbdim, 1, klev);
  [[maybe_unused]] A2<double> zsumtop(1, kbdim, 1, klev);
  [[maybe_unused]] A2<double> zsumbot(1, kbdim, 1, klev);
  [[maybe_unused]] double zw = uninit_value<double>();
  [[maybe_unused]] double zrc = uninit_value<double>();
  [[maybe_unused]] A3<double> zmasssum(1, kbdim, 1, klev, 1, nmodes);
  [[maybe_unused]] A3<double> za(1, kbdim, 1, klev, 1, nmodes);
  [[maybe_unused]] A3<double> zb(1, kbdim, 1, klev, 1, nmodes);
  [[maybe_unused]] A3<double> zsm(1, kbdim, 1, klev, 1, nmodes);
  [[maybe_unused]] A3<double> zcdnc(1, kbdim, 1, klev, 1, nwbins);
  [[maybe_unused]] A1<double> zcdnc_tmp(1, nwbins);
  [[maybe_unused]] double zcdncm = uninit_value<double>();
  [[maybe_unused]] A2<double> psmax2(1, kbdim, 1, klev);
  [[maybe_unused]] A4<double> zndtopm(1, kbdim, 1, klev, 1, nmodes, 1, nwbins);
  [[maybe_unused]] A4<double> zndbotm(1, kbdim, 1, klev, 1, nmodes, 1, nwbins);
  [[maybe_unused]] A3<double> zndtop(1, kbdim, 1, klev, 1, nwbins);
  [[maybe_unused]] A3<double> zndbot(1, kbdim, 1, klev, 1, nwbins);
  [[maybe_unused]] int zclsloc = uninit_value<int>();
  [[maybe_unused]] double zcls = uninit_value<double>();
  [[maybe_unused]] double cthomi = uninit_value<double>();
  [[maybe_unused]] double lc_sq = uninit_value<double>();
  [[maybe_unused]] A1<double> no_ions_div_mm(1, glomap_variables_local.ncp);
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((!l_ukca_constants_available)) {
    throw std::runtime_error("ukca_abdulrazzak_ghan: lines 250-252 not ported (not run in the BOMEX reference)");
  }
  component = glomap_variables_local.component.view();
  mm = glomap_variables_local.mm.view();
  mode = glomap_variables_local.mode.view();
  ncp = &glomap_variables_local.ncp;
  no_ions = glomap_variables_local.no_ions.view();
  rhocomp = glomap_variables_local.rhocomp.view();
  sigmag = glomap_variables_local.sigmag.view();
  modesol = glomap_variables_local.modesol.view();
  topmode = &glomap_variables_local.topmode;
  cthomi = (zerodegc - 35.0);
  lc_sq = fipow(lc, 2);
  for (int _i3 = 1; _i3 <= nmodes; ++_i3)
    for (int _i2 = 1; _i2 <= klev; ++_i2)
      for (int _i1 = 1; _i1 <= kbdim; ++_i1)
        zmasssum(_i1, _i2, _i3) = 0.0;
  for (int _i6 = 1; _i6 <= nmodes; ++_i6)
    for (int _i5 = 1; _i5 <= klev; ++_i5)
      for (int _i4 = 1; _i4 <= kbdim; ++_i4)
        za(_i4, _i5, _i6) = 0.0;
  for (int _i9 = 1; _i9 <= nmodes; ++_i9)
    for (int _i8 = 1; _i8 <= klev; ++_i8)
      for (int _i7 = 1; _i7 <= kbdim; ++_i7)
        zb(_i7, _i8, _i9) = 0.0;
  for (int _i11 = 1; _i11 <= klev; ++_i11)
    for (int _i10 = 1; _i10 <= kbdim; ++_i10)
      pcdncact(_i10, _i11) = 0.0;
  for (int _i14 = 1; _i14 <= nmodes; ++_i14)
    for (int _i13 = 1; _i13 <= klev; ++_i13)
      for (int _i12 = 1; _i12 <= kbdim; ++_i12)
        pcdncactm(_i12, _i13, _i14) = 0.0;
  for (int _i17 = 1; _i17 <= nwbins; ++_i17)
    for (int _i16 = 1; _i16 <= klev; ++_i16)
      for (int _i15 = 1; _i15 <= kbdim; ++_i15)
        zcdnc(_i15, _i16, _i17) = 0.0;
  zcdncm = 0.0;
  zeps = std::numeric_limits<double>::epsilon();
  { const int _e18 = (*topmode);
  for (jmod = 1; jmod <= _e18; ++jmod) {
    zsigmaln(jmod) = std::log(sigmag(jmod));
  } }
  { const int _e19 = (*topmode);
  for (jmod = 1; jmod <= _e19; ++jmod) {
    if (mode(jmod)) {
      for (int _i21 = 1; _i21 <= klev; ++_i21)
        for (int _i20 = 1; _i20 <= kbdim; ++_i20)
          zsumtop(_i20, _i21) = 0.0;
      for (int _i23 = 1; _i23 <= klev; ++_i23)
        for (int _i22 = 1; _i22 <= kbdim; ++_i22)
          zsumbot(_i22, _i23) = 0.0;
      if (l_fix_ukca_hygroscopicities_local) {
        throw std::runtime_error("ukca_abdulrazzak_ghan: lines 317-330 not ported (not run in the BOMEX reference)");
      } else {
        { const int _e24 = (*ncp);
        for (jcp = 1; jcp <= _e24; ++jcp) {
          if (component(jmod, jcp)) {
            { const int _e25 = klev;
            for (jk = 1; jk <= _e25; ++jk) {
              { const int _e26 = kbdim;
              for (jl = 1; jl <= _e26; ++jl) {
                zmasssum(jl, jk, jmod) = (zmasssum(jl, jk, jmod) + pxtm1(jl, jk, jmod, jcp));
              } }
            } }
          }
        } }
        { const int _e27 = (*ncp);
        for (jcp = 1; jcp <= _e27; ++jcp) {
          if ((component(jmod, jcp) && (fnint(no_ions(jcp)) > 0))) {
            { const int _e28 = klev;
            for (jk = 1; jk <= _e28; ++jk) {
              { const int _e29 = kbdim;
              for (jl = 1; jl <= _e29; ++jl) {
                if ((zmasssum(jl, jk, jmod) > zeps)) {
                  zmassfrac = (pxtm1(jl, jk, jmod, jcp) / zmasssum(jl, jk, jmod));
                  zsumtop(jl, jk) = (zsumtop(jl, jk) + (((((pxtm1(jl, jk, jmod, jcp) * no_ions(jcp)) * zosm) * zmassfrac) / mm(jcp))));
                  zsumbot(jl, jk) = (zsumbot(jl, jk) + ((pxtm1(jl, jk, jmod, jcp) / rhocomp(jcp))));
                }
              } }
            } }
          }
        } }
      }
      { const int _e30 = klev;
      for (jk = 1; jk <= _e30; ++jk) {
        { const int _e31 = kbdim;
        for (jl = 1; jl <= _e31; ++jl) {
          if ((zsumbot(jl, jk) > zeps)) {
            zb(jl, jk, jmod) = (((mmw * zsumtop(jl, jk))) / ((rho_water * zsumbot(jl, jk))));
            za(jl, jk, jmod) = ((((2.0 * zsten) * mmw)) / (((rho_water * rmol) * ptm1(jl, jk))));
          }
        } }
      } }
    }
  } }
  { const int _e32 = nwbins;
  for (jw = 1; jw <= _e32; ++jw) {
    for (int _i35 = 1; _i35 <= nmodes; ++_i35)
      for (int _i34 = 1; _i34 <= klev; ++_i34)
        for (int _i33 = 1; _i33 <= kbdim; ++_i33)
          zsm(_i33, _i34, _i35) = 0.0;
    { const int _e36 = klev;
    for (jk = 1; jk <= _e36; ++jk) {
      { const int _e37 = kbdim;
      for (jl = 1; jl <= _e37; ++jl) {
        zw = pwarr(jl, jk, jw);
        if (((((zw > zeps)) && ((pqm1(jl, jk) > zeps))) && ((ptm1(jl, jk) > cthomi)))) {
          zalpha = (((((gg * mmw) * lc)) / (((cp * rmol) * fipow(ptm1(jl, jk), 2)))) - (((gg * m_air)) / ((rmol * ptm1(jl, jk)))));
          zgamma = ((((rmol * ptm1(jl, jk))) / ((pesw(jl, jk) * mmw))) + (((mmw * lc_sq)) / ((((cp * papm1(jl, jk)) * m_air) * ptm1(jl, jk)))));
          zdif = (((0.211 * ((p0 / papm1(jl, jk)))) * (frpow(((ptm1(jl, jk) / zerodegc)), 1.94))) * 1.0e-4);
          zka = (((5.69 + (0.017 * ((ptm1(jl, jk) - zerodegc))))) * 1.0e-5);
          zk = ((zka * 4.186) * 1.0e2);
          zgrowth = (1.0 / ((((((rho_water * rmol) * ptm1(jl, jk))) / (((pesw(jl, jk) * zdif) * mmw))) + ((((lc * rho_water)) / ((zk * ptm1(jl, jk)))) * (((((lc * mmw)) / ((ptm1(jl, jk) * rmol))) - 1.0))))));
          zsum = 0.0;
          { const int _e38 = (*topmode);
          for (jmod = 1; jmod <= _e38; ++jmod) {
            if ((mode(jmod) && (((modesol(jmod) == 1) || (!l_fix_ukca_hygroscopicities_local))))) {
              if (((((pn(jl, jk, jmod) > zeps) && (prdry(jl, jk, jmod) > 1.0e-9)) && (za(jl, jk, jmod) > zeps)) && (zb(jl, jk, jmod) > zeps))) {
                zf = (0.5 * std::exp((2.5 * fipow(zsigmaln(jmod), 2))));
                zg = (1.0 + (0.25 * zsigmaln(jmod)));
                zxi = (((2.0 * za(jl, jk, jmod)) / 3.0) * std::sqrt(((zalpha * zw) / zgrowth)));
                zeta = ((frpow((((zalpha * zw) / zgrowth)), 1.5)) / (((((2.0 * pi) * rho_water) * zgamma) * pn(jl, jk, jmod))));
                zsm(jl, jk, jmod) = ((2.0 / std::sqrt(zb(jl, jk, jmod))) * frpow(((za(jl, jk, jmod) / ((3.0 * prdry(jl, jk, jmod))))), 1.5));
                zsum = (zsum + (((1.0 / fipow(zsm(jl, jk, jmod), 2)) * (((zf * frpow(((zxi / zeta)), 1.5)) + (zg * frpow(((fipow(zsm(jl, jk, jmod), 2) / ((zeta + (3.0 * zxi))))), 0.75)))))));
              }
            }
          } }
          if ((zsum > zeps)) {
            zsmax(jl, jk) = (1.0 / std::sqrt(zsum));
          } else {
            zsmax(jl, jk) = 0.0;
          }
        } else {
          zsmax(jl, jk) = 0.0;
        }
        psmax2(jl, jk) = zsmax(jl, jk);
      } }
    } }
    for (int _i41 = 1; _i41 <= nmodes; ++_i41)
      for (int _i40 = 1; _i40 <= klev; ++_i40)
        for (int _i39 = 1; _i39 <= kbdim; ++_i39)
          zndtopm(_i39, _i40, _i41, jw) = 0.0;
    for (int _i44 = 1; _i44 <= nmodes; ++_i44)
      for (int _i43 = 1; _i43 <= klev; ++_i43)
        for (int _i42 = 1; _i42 <= kbdim; ++_i42)
          zndbotm(_i42, _i43, _i44, jw) = 0.0;
    for (int _i46 = 1; _i46 <= klev; ++_i46)
      for (int _i45 = 1; _i45 <= kbdim; ++_i45)
        zndtop(_i45, _i46, jw) = 0.0;
    for (int _i48 = 1; _i48 <= klev; ++_i48)
      for (int _i47 = 1; _i47 <= kbdim; ++_i47)
        zndbot(_i47, _i48, jw) = 0.0;
    { const int _e49 = klev;
    for (jk = 1; jk <= _e49; ++jk) {
      { const int _e50 = kbdim;
      for (jl = 1; jl <= _e50; ++jl) {
        zpwdw = (pwpdf(jl, jk, jw) * pwbin(jl, jk, jw));
        zwpwdw = (pwarr(jl, jk, jw) * zpwdw);
        if (((zwpwdw < zeps) && (printstatus == prstatus_diag))) {
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_abdulrazzak_ghan")), nullptr, nullptr, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_abdulrazzak_ghan")), nullptr, nullptr, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_abdulrazzak_ghan")), nullptr, nullptr, nullptr, nullptr);
          umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_abdulrazzak_ghan")), nullptr, nullptr, nullptr, nullptr);
        }
        { const int _e51 = (*topmode);
        for (jmod = 1; jmod <= _e51; ++jmod) {
          if ((mode(jmod) && (((modesol(jmod) == 1) || (!l_fix_ukca_hygroscopicities_local))))) {
            if (((((psmax2(jl, jk) > zeps) && (zsm(jl, jk, jmod) > zeps)) && (pn(jl, jk, jmod) > zeps)) && (prdry(jl, jk, jmod) > 1.0e-9))) {
              zrc = (prdry(jl, jk, jmod) * frpow(((zsm(jl, jk, jmod) / psmax2(jl, jk))), ((2.0 / 3.0))));
              zerf_ratio = ((std::log((zrc / prdry(jl, jk, jmod))) / std::sqrt(2.0)) / zsigmaln(jmod));
              zcdnc(jl, jk, jw) = (zcdnc(jl, jk, jw) + ((0.5 * pn(jl, jk, jmod)) * ((1 - umerf(zerf_ratio)))));
              zcdncm = ((0.5 * pn(jl, jk, jmod)) * ((1 - umerf(zerf_ratio))));
              zndtopm(jl, jk, jmod, jw) = (zcdncm * zpwdw);
            }
            zndbotm(jl, jk, jmod, jw) = zpwdw;
          }
        } }
        zndtop(jl, jk, jw) = (zcdnc(jl, jk, jw) * zpwdw);
        zndbot(jl, jk, jw) = zpwdw;
      } }
    } }
    if ((jw == nwbins)) {
      for (int _i53 = 1; _i53 <= klev; ++_i53)
        for (int _i52 = 1; _i52 <= kbdim; ++_i52)
          psmax(_i52, _i53) = psmax2(_i52, _i53);
    }
  } }
  { const int _e54 = nwbins;
  for (jw = 2; jw <= _e54; ++jw) {
    { const int _e55 = (*topmode);
    for (jmod = 1; jmod <= _e55; ++jmod) {
      if ((((mode(jmod) && (modesol(jmod) == 1))) || (!l_fix_ukca_hygroscopicities_local))) {
        { const int _e56 = klev;
        for (jk = 1; jk <= _e56; ++jk) {
          { const int _e57 = kbdim;
          for (jl = 1; jl <= _e57; ++jl) {
            zndtopm(jl, jk, jmod, 1) = (zndtopm(jl, jk, jmod, 1) + zndtopm(jl, jk, jmod, jw));
            zndbotm(jl, jk, jmod, 1) = (zndbotm(jl, jk, jmod, 1) + zndbotm(jl, jk, jmod, jw));
          } }
        } }
      }
    } }
    { const int _e58 = klev;
    for (jk = 1; jk <= _e58; ++jk) {
      { const int _e59 = kbdim;
      for (jl = 1; jl <= _e59; ++jl) {
        zndtop(jl, jk, 1) = (zndtop(jl, jk, 1) + zndtop(jl, jk, jw));
        zndbot(jl, jk, 1) = (zndbot(jl, jk, 1) + zndbot(jl, jk, jw));
      } }
    } }
  } }
  { const int _e60 = klev;
  for (jk = 1; jk <= _e60; ++jk) {
    { const int _e61 = kbdim;
    for (jl = 1; jl <= _e61; ++jl) {
      { const int _e62 = (*topmode);
      for (jmod = 1; jmod <= _e62; ++jmod) {
        if ((mode(jmod) && (((modesol(jmod) == 1) || (!l_fix_ukca_hygroscopicities_local))))) {
          if ((zndbotm(jl, jk, jmod, 1) < zeps)) {
            if ((printstatus == prstatus_diag)) {
              throw std::runtime_error("ukca_abdulrazzak_ghan: lines 640-644 not ported (not run in the BOMEX reference)");
            }
            pcdncactm(jl, jk, jmod) = 0.0;
          } else {
            pcdncactm(jl, jk, jmod) = (zndtopm(jl, jk, jmod, 1) / zndbotm(jl, jk, jmod, 1));
          }
        }
      } }
      if ((zndbot(jl, jk, 1) > zeps)) {
        pcdncact(jl, jk) = (zndtop(jl, jk, 1) / zndbot(jl, jk, 1));
      } else {
        if ((printstatus == prstatus_diag)) {
          throw std::runtime_error("ukca_abdulrazzak_ghan: lines 659-661 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  } }
  { const int _e63 = klev;
  for (jk = 1; jk <= _e63; ++jk) {
    { const int _e64 = kbdim;
    for (jl = 1; jl <= _e64; ++jl) {
      for (int _i65 = 1; _i65 <= nwbins; ++_i65)
        zcdnc_tmp(_i65) = zcdnc(jl, jk, _i65);
      activclosest(ptr(zcdnc_tmp), nwbins, pcdncact(jl, jk), zcls, zclsloc);
      pwchar(jl, jk) = pwarr(jl, jk, zclsloc);
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
