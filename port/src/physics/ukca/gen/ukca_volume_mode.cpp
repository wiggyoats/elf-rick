// ukca_volume_mode (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_volume_mode.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/glomap_clim_option_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/ukca_vapour.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// ukca_volume_mode (ukca_volume_mode.f90 lines 48-913)
void ukca_volume_mode(glomap_variables_type& glomap_variables_local, int nbox, double* nd_p, double* md_p, double* mdt_p, double* rh_p, double* dvol_p, double* drydp_p, double* t_p, double* pmid_p, double* s_p, double* mdwat_p, double* wvol_p, double* wetdp_p, double* rhopar_p, double* pvol_p, double* pvol_wat_p) {
  using glomap_clim_option_mod::l_glomap_clim_radaer;
  using ukca_constants::pi;
  using ukca_constants::mmw;
  using ukca_config_constants_mod::rho_water;
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::rho_so4;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nanion;
  using ukca_mode_setup::ncation;
  using ukca_config_specification_mod::glomap_config;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables_local.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V1<double> rh{rh_p, 1};
  V2<double> dvol{dvol_p, 1, (nbox), 1, (nmodes)};
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V1<double> t{t_p, 1};
  V1<double> pmid{pmid_p, 1};
  V1<double> s{s_p, 1};
  V2<double> mdwat{mdwat_p, 1, (nbox), 1, (nmodes)};
  V2<double> wvol{wvol_p, 1, (nbox), 1, (nmodes)};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V2<double> rhopar{rhopar_p, 1, (nbox), 1, (nmodes)};
  V3<double> pvol{pvol_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables_local.ncp)};
  V2<double> pvol_wat{pvol_wat_p, 1, (nbox), 1, (nmodes)};
  const double fhyg_aom = 0.65;
  const double mm_age_org = 0.150;
  const double mm_pom = 0.0168;
  const double putls = 1.5e4;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_VOLUME_MODE";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> rhocomp;
  [[maybe_unused]] V1<lg> soluble;
  [[maybe_unused]] V1<double> x;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A1<int> jjl(1, 1);
  [[maybe_unused]] int iimode = uninit_value<int>();
  [[maybe_unused]] int iicp = uninit_value<int>();
  [[maybe_unused]] A1<int> ierr(1, nbox);
  [[maybe_unused]] A1<lg> mask(1, nbox);
  [[maybe_unused]] A1<lg> mask_sol(1, nbox);
  [[maybe_unused]] A1<lg> mask_nosol(1, nbox);
  [[maybe_unused]] A1<lg> mask_error(1, nbox);
  [[maybe_unused]] A2<lg> ions(1, nbox, (-nanion), ncation);
  [[maybe_unused]] A1<double> corrh(1, nbox);
  [[maybe_unused]] A1<double> mdsol(1, nbox);
  [[maybe_unused]] A1<double> rhosol(1, nbox);
  [[maybe_unused]] A1<double> wc(1, nbox);
  [[maybe_unused]] A1<double> rhotmp(1, nbox);
  [[maybe_unused]] A1<double> rhotmp2(1, nbox);
  [[maybe_unused]] A1<double> denom(1, nbox);
  [[maybe_unused]] A1<double> denom2(1, nbox);
  [[maybe_unused]] double piovrsix = uninit_value<double>();
  [[maybe_unused]] A1<double> sixovrpix(1, nmodes);
  [[maybe_unused]] A1<double> mm_ovravc(1, glomap_variables_local.ncp);
  [[maybe_unused]] double mmwovravc = uninit_value<double>();
  [[maybe_unused]] A1<double> mm_ovravcrhocp(1, glomap_variables_local.ncp);
  [[maybe_unused]] A1<double> mm_rhocp(1, glomap_variables_local.ncp);
  [[maybe_unused]] double mmwrhow = uninit_value<double>();
  [[maybe_unused]] double f_ao = uninit_value<double>();
  [[maybe_unused]] A2<double> cl(1, nbox, (-nanion), ncation);
  [[maybe_unused]] A3<double> mdcopy(1, nbox, 1, nmodes, 1, glomap_variables_local.ncp);
  [[maybe_unused]] A2<double> tmp1(1, nbox, 1, nmodes);
  [[maybe_unused]] A1<double> rp(1, nbox);
  [[maybe_unused]] A1<double> wts(1, nbox);
  [[maybe_unused]] A1<double> rhosol_strat(1, nbox);
  [[maybe_unused]] A1<double> massh2so4kg(1, nbox);
  [[maybe_unused]] A1<double> masswaterkg(1, nbox);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables_local.component.view();
  mfrac_0 = glomap_variables_local.mfrac_0.view();
  mm = glomap_variables_local.mm.view();
  mode = glomap_variables_local.mode.view();
  modesol = glomap_variables_local.modesol.view();
  ncp = &glomap_variables_local.ncp;
  num_eps = glomap_variables_local.num_eps.view();
  rhocomp = glomap_variables_local.rhocomp.view();
  soluble = glomap_variables_local.soluble.view();
  x = glomap_variables_local.x.view();
  for (int _i1 = 1; _i1 <= nbox; ++_i1)
    rp(_i1) = 100.0e-9;
  ukca_vapour(nbox, ptr(t), ptr(pmid), ptr(s), ptr(rp), ptr(wts), ptr(rhosol_strat));
  piovrsix = (pi / 6.0);
  for (int _i2 = 1; _i2 <= nmodes; ++_i2)
    sixovrpix(_i2) = (1.0 / ((x((_i2 - (1) + (x.lb(1)))) * piovrsix)));
  for (int _i3 = 1; _i3 <= glomap_variables_local.ncp; ++_i3)
    mm_ovravc(_i3) = (mm((_i3 - (1) + (mm.lb(1)))) / avogadro);
  mmwovravc = (mmw / avogadro);
  for (int _i4 = 1; _i4 <= glomap_variables_local.ncp; ++_i4)
    mm_ovravcrhocp(_i4) = (mm_ovravc(_i4) / rhocomp((_i4 - (1) + (rhocomp.lb(1)))));
  for (int _i5 = 1; _i5 <= glomap_variables_local.ncp; ++_i5)
    mm_rhocp(_i5) = (mm((_i5 - (1) + (mm.lb(1)))) * rhocomp((_i5 - (1) + (rhocomp.lb(1)))));
  mmwrhow = (mmw * rho_water);
  for (int _i6 = 1; _i6 <= nbox; ++_i6)
    denom(_i6) = 0.0;
  for (int _i7 = 1; _i7 <= nbox; ++_i7)
    denom2(_i7) = 0.0;
  for (int _i10 = 1; _i10 <= glomap_variables_local.ncp; ++_i10)
    for (int _i9 = 1; _i9 <= nmodes; ++_i9)
      for (int _i8 = 1; _i8 <= nbox; ++_i8)
        mdcopy(_i8, _i9, _i10) = md(_i8, _i9, _i10);
  for (int _i11 = 1; _i11 <= nbox; ++_i11)
    corrh(_i11) = rh(_i11);
  for (int _i12 = 1; _i12 <= nbox; ++_i12)
    if (((corrh(_i12) > 0.9))) corrh(_i12) = 0.9;
  for (int _i13 = 1; _i13 <= nbox; ++_i13)
    if (((corrh(_i13) < 0.1))) corrh(_i13) = 0.1;
  { const int _e14 = nmodes;
  for (imode = 1; imode <= _e14; ++imode) {
    if (mode(imode)) {
      for (int _i15 = 1; _i15 <= nbox; ++_i15)
        mask(_i15) = ((nd(_i15, imode) > num_eps(imode)));
      if ((modesol(imode) == 1)) {
        throw std::runtime_error("ukca_volume_mode: lines 328-647 not ported (not run in the BOMEX reference)");
      } else {
        for (int _i16 = 1; _i16 <= nbox; ++_i16)
          pvol_wat(_i16, imode) = 0.0;
        for (int _i17 = 1; _i17 <= nbox; ++_i17)
          wvol(_i17, imode) = dvol(_i17, imode);
        for (int _i18 = 1; _i18 <= nbox; ++_i18)
          mdwat(_i18, imode) = 0.0;
        { const int _e19 = (*ncp);
        for (icp = 1; icp <= _e19; ++icp) {
          if (component(imode, icp)) {
            for (int _i20 = 1; _i20 <= nbox; ++_i20)
              pvol(_i20, imode, icp) = (md(_i20, imode, icp) * mm_ovravcrhocp(icp));
          }
        } }
        for (int _i21 = 1; _i21 <= nbox; ++_i21)
          rhotmp2(_i21) = 0.0;
        for (int _i22 = 1; _i22 <= nbox; ++_i22)
          denom2(_i22) = 0.0;
        { const int _e23 = (*ncp);
        for (icp = 1; icp <= _e23; ++icp) {
          if (component(imode, icp)) {
            for (int _i24 = 1; _i24 <= nbox; ++_i24)
              if ((mask(_i24))) rhotmp2(_i24) = (rhotmp2(_i24) + (md(_i24, imode, icp) * mm_rhocp(icp)));
            for (int _i25 = 1; _i25 <= nbox; ++_i25)
              if ((mask(_i25))) denom2(_i25) = (denom2(_i25) + (md(_i25, imode, icp) * mm(icp)));
          }
        } }
        for (int _i26 = 1; _i26 <= nbox; ++_i26)
          if ((mask(_i26))) rhopar(_i26, imode) = (rhotmp2(_i26) / denom2(_i26));
        for (int _i27 = 1; _i27 <= nbox; ++_i27)
          if (!(mask(_i27))) rhopar(_i27, imode) = rho_so4;
      }
    } else {
      for (int _i28 = 1; _i28 <= nbox; ++_i28)
        pvol_wat(_i28, imode) = 0.0;
      for (int _i29 = 1; _i29 <= nbox; ++_i29)
        wvol(_i29, imode) = dvol(_i29, imode);
      for (int _i30 = 1; _i30 <= nbox; ++_i30)
        mdwat(_i30, imode) = 0.0;
      for (int _i31 = 1; _i31 <= nbox; ++_i31)
        rhopar(_i31, imode) = rho_so4;
      { const int _e32 = (*ncp);
      for (icp = 1; icp <= _e32; ++icp) {
        if (component(imode, icp)) {
          for (int _i33 = 1; _i33 <= nbox; ++_i33)
            pvol(_i33, imode, icp) = (dvol(_i33, imode) * mfrac_0(imode, icp));
        }
      } }
    }
  } }
  { const int _e34 = nmodes;
  for (imode = 1; imode <= _e34; ++imode) {
    for (int _i35 = 1; _i35 <= nbox; ++_i35)
      tmp1(_i35, imode) = (sixovrpix(imode) * wvol(_i35, imode));
  } }
  cubrt_v((nmodes * nbox), ptr(tmp1), ptr(wetdp));
  { const int _e36 = nmodes;
  for (imode = 1; imode <= _e36; ++imode) {
    if ((!mode(imode))) {
      for (int _i37 = 1; _i37 <= nbox; ++_i37)
        wetdp(_i37, imode) = drydp(_i37, imode);
    }
  } }
  { const int _e38 = nmodes;
  for (imode = 1; imode <= _e38; ++imode) {
    if ((((((([&]() { double _sum40 = std::numeric_limits<double>::infinity(); for (int _i39 = 1; _i39 <= nbox; ++_i39)  _sum40 = fmin2(_sum40, (wetdp(_i39, imode))); return _sum40; }() <= 0.0)) || (([&]() { double _sum42 = std::numeric_limits<double>::infinity(); for (int _i41 = 1; _i41 <= nbox; ++_i41)  _sum42 = fmin2(_sum42, (drydp(_i41, imode))); return _sum42; }() <= 0.0))) || (([&]() { double _sum44 = std::numeric_limits<double>::infinity(); for (int _i43 = 1; _i43 <= nbox; ++_i43)  _sum44 = fmin2(_sum44, (wvol(_i43, imode))); return _sum44; }() <= 0.0))) || (([&]() { double _sum46 = std::numeric_limits<double>::infinity(); for (int _i45 = 1; _i45 <= nbox; ++_i45)  _sum46 = fmin2(_sum46, (dvol(_i45, imode))); return _sum46; }() <= 0.0))) || (([&]() { double _sum48 = std::numeric_limits<double>::infinity(); for (int _i47 = 1; _i47 <= nbox; ++_i47)  _sum48 = fmin2(_sum48, (rhopar(_i47, imode))); return _sum48; }() <= 0.0)))) {
      throw std::runtime_error("ukca_volume_mode: lines 721-888 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((glomap_config.l_fix_neg_pvol_wat || l_glomap_clim_radaer)) {
    { const int _e49 = nmodes;
    for (imode = 1; imode <= _e49; ++imode) {
      if (((([&]() { double _sum51 = std::numeric_limits<double>::infinity(); for (int _i50 = 1; _i50 <= nbox; ++_i50)  _sum51 = fmin2(_sum51, (pvol_wat(_i50, imode))); return _sum51; }() < 0.0)) || (([&]() { double _sum53 = std::numeric_limits<double>::infinity(); for (int _i52 = 1; _i52 <= nbox; ++_i52)  _sum53 = fmin2(_sum53, (mdwat(_i52, imode))); return _sum53; }() < 0.0)))) {
        throw std::runtime_error("ukca_volume_mode: lines 897-906 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
