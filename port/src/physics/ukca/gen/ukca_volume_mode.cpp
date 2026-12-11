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
#include "physics/ukca/gen/ukca_water_content_v.hpp"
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
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_no3;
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
  for (int _i12 = 1; _i12 <= nbox; ++_i12) {
    const bool _m13 = (corrh(_i12) > 0.9);
    if (_m13) corrh(_i12) = 0.9;
  }
  for (int _i14 = 1; _i14 <= nbox; ++_i14) {
    const bool _m15 = (corrh(_i14) < 0.1);
    if (_m15) corrh(_i14) = 0.1;
  }
  { const int _e16 = nmodes;
  for (imode = 1; imode <= _e16; ++imode) {
    if (mode(imode)) {
      for (int _i17 = 1; _i17 <= nbox; ++_i17)
        mask(_i17) = ((nd(_i17, imode) > num_eps(imode)));
      if ((modesol(imode) == 1)) {
        for (int _i18 = 1; _i18 <= nbox; ++_i18)
          mdsol(_i18) = 0.0;
        { const int _e19 = (*ncp);
        for (icp = 1; icp <= _e19; ++icp) {
          if (component(imode, icp)) {
            if (soluble(icp)) {
              for (int _i20 = 1; _i20 <= nbox; ++_i20)
                if ((mask(_i20))) mdsol(_i20) = (mdsol(_i20) + md(_i20, imode, icp));
            }
          }
        } }
        for (int _i21 = 1; _i21 <= nbox; ++_i21)
          mask_sol(_i21) = ((mask(_i21) && ((mdsol(_i21) > 0.0))));
        for (int _i22 = 1; _i22 <= nbox; ++_i22)
          mask_nosol(_i22) = ((mask(_i22) && ((mdsol(_i22) == 0.0))));
        f_ao = (mm_age_org / mm_pom);
        for (int _i23 = 1; _i23 <= nbox; ++_i23)
          mask(_i23) = ((nd(_i23, imode) > num_eps(imode)));
        { const int _e24 = ncation;
        for (i = (-nanion); i <= _e24; ++i) {
          for (int _i25 = 1; _i25 <= nbox; ++_i25)
            cl(_i25, i) = 0.0;
        } }
        if ((glomap_config.i_mode_setup == 11)) {
          for (int _i26 = 1; _i26 <= nbox; ++_i26)
            mdcopy(_i26, imode, cp_su) = (glomap_config.solinsol_hygro_ratio(1) * (md(_i26, imode, cp_su)));
          for (int _i27 = 1; _i27 <= nbox; ++_i27)
            mdcopy(_i27, imode, cp_cl) = (glomap_config.solinsol_hygro_ratio(2) * (md(_i27, imode, cp_su)));
          for (int _i28 = 1; _i28 <= nbox; ++_i28)
            mdcopy(_i28, imode, cp_oc) = (glomap_config.solinsol_hygro_ratio(4) * (md(_i28, imode, cp_su)));
        }
        if ((component(imode, cp_su) || ((glomap_config.i_mode_setup == 11)))) {
          for (int _i29 = 1; _i29 <= nbox; ++_i29)
            cl(_i29, (-2)) = (mdcopy(_i29, imode, cp_su) / avogadro);
        }
        if (component(imode, cp_so)) {
          for (int _i30 = 1; _i30 <= nbox; ++_i30)
            cl(_i30, (-2)) = (cl(_i30, (-2)) + (((fhyg_aom / avogadro)) * ((md(_i30, imode, cp_so) / f_ao))));
        }
        if ((component(imode, cp_oc) || ((glomap_config.i_mode_setup == 11)))) {
          for (int _i31 = 1; _i31 <= nbox; ++_i31)
            cl(_i31, (-2)) = (cl(_i31, (-2)) + (((fhyg_aom / avogadro)) * ((mdcopy(_i31, imode, cp_oc) / f_ao))));
        }
        if ((component(imode, cp_cl) || ((glomap_config.i_mode_setup == 11)))) {
          for (int _i32 = 1; _i32 <= nbox; ++_i32)
            cl(_i32, 3) = (mdcopy(_i32, imode, cp_cl) / avogadro);
          for (int _i33 = 1; _i33 <= nbox; ++_i33)
            cl(_i33, (-4)) = (mdcopy(_i33, imode, cp_cl) / avogadro);
        }
        if ((component.ub(2) >= cp_no3)) {
          throw std::runtime_error("ukca_volume_mode: lines 415-428 not ported (not run in the BOMEX reference)");
        }
        for (int _i34 = 1; _i34 <= nbox; ++_i34)
          cl(_i34, 1) = fmax2((((((((2.0 * cl(_i34, (-2))) + cl(_i34, (-1))) + cl(_i34, (-3))) + cl(_i34, (-4))) - cl(_i34, 2)) - cl(_i34, 3))), 0.0);
        { const int _e35 = ncation;
        for (i = (-nanion); i <= _e35; ++i) {
          for (int _i36 = 1; _i36 <= nbox; ++_i36)
            ions(_i36, i) = ((cl(_i36, i) > 0.0));
        } }
        ukca_water_content_v(nbox, ptr(mask), ptr(cl), ptr(corrh), ptr(ions), ptr(wc));
        for (int _i37 = 1; _i37 <= nbox; ++_i37)
          if ((mask(_i37))) mdwat(_i37, imode) = (wc(_i37) * avogadro);
        for (int _i38 = 1; _i38 <= nbox; ++_i38)
          if (((mask(_i38) && ((pmid(_i38) < putls))))) massh2so4kg(_i38) = ((md(_i38, imode, cp_su) * mm(cp_su)) / avogadro);
        for (int _i39 = 1; _i39 <= nbox; ++_i39)
          if (((mask(_i39) && ((pmid(_i39) < putls))))) masswaterkg(_i39) = ((((100.0 / wts(_i39)) - 1.0)) * massh2so4kg(_i39));
        for (int _i40 = 1; _i40 <= nbox; ++_i40)
          if (((mask(_i40) && ((pmid(_i40) < putls))))) mdwat(_i40, imode) = (masswaterkg(_i40) / mmwovravc);
        for (int _i41 = 1; _i41 <= nbox; ++_i41)
          if ((mask(_i41))) rhotmp(_i41) = (mdwat(_i41, imode) * mmwrhow);
        for (int _i42 = 1; _i42 <= nbox; ++_i42)
          if ((mask(_i42))) rhotmp2(_i42) = rhotmp(_i42);
        for (int _i43 = 1; _i43 <= nbox; ++_i43)
          if ((mask(_i43))) denom(_i43) = (mdwat(_i43, imode) * mmw);
        for (int _i44 = 1; _i44 <= nbox; ++_i44)
          if ((mask(_i44))) denom2(_i44) = denom(_i44);
        for (int _i45 = 1; _i45 <= nbox; ++_i45)
          if (!(mask(_i45))) mdwat(_i45, imode) = 0.0;
        for (int _i46 = 1; _i46 <= nbox; ++_i46)
          if (!(mask(_i46))) rhotmp(_i46) = 0.0;
        for (int _i47 = 1; _i47 <= nbox; ++_i47)
          if (!(mask(_i47))) denom(_i47) = 0.0;
        for (int _i48 = 1; _i48 <= nbox; ++_i48)
          if (!(mask(_i48))) rhotmp2(_i48) = 0.0;
        for (int _i49 = 1; _i49 <= nbox; ++_i49)
          if (!(mask(_i49))) denom2(_i49) = 0.0;
        { const int _e50 = (*ncp);
        for (icp = 1; icp <= _e50; ++icp) {
          if (component(imode, icp)) {
            if (soluble(icp)) {
              for (int _i51 = 1; _i51 <= nbox; ++_i51)
                if ((mask(_i51))) rhotmp(_i51) = (rhotmp(_i51) + (md(_i51, imode, icp) * mm_rhocp(icp)));
              for (int _i52 = 1; _i52 <= nbox; ++_i52)
                if ((mask(_i52))) denom(_i52) = (denom(_i52) + (md(_i52, imode, icp) * mm(icp)));
            }
            for (int _i53 = 1; _i53 <= nbox; ++_i53)
              if ((mask(_i53))) rhotmp2(_i53) = (rhotmp2(_i53) + (md(_i53, imode, icp) * mm_rhocp(icp)));
            for (int _i54 = 1; _i54 <= nbox; ++_i54)
              if ((mask(_i54))) denom2(_i54) = (denom2(_i54) + (md(_i54, imode, icp) * mm(icp)));
          }
        } }
        for (int _i55 = 1; _i55 <= nbox; ++_i55)
          mask_error(_i55) = ((mask_sol(_i55) && ((denom(_i55) <= 0.0))));
        for (int _i56 = 1; _i56 <= nbox; ++_i56)
          ierr(_i56) = 0;
        for (int _i57 = 1; _i57 <= nbox; ++_i57)
          if ((mask_error(_i57))) ierr(_i57) = 1;
        if (([&]() { int _sum59 = 0; for (int _i58 = 1; _i58 <= nbox; ++_i58)  _sum59 += (ierr(_i58)); return _sum59; }() > 0)) {
          throw std::runtime_error("ukca_volume_mode: lines 493-585 not ported (not run in the BOMEX reference)");
        }
        for (int _i60 = 1; _i60 <= nbox; ++_i60)
          if ((mask_sol(_i60))) rhosol(_i60) = (rhotmp(_i60) / denom(_i60));
        for (int _i61 = 1; _i61 <= nbox; ++_i61)
          if (((mask_sol(_i61) && ((pmid(_i61) < putls))))) rhosol(_i61) = rhosol_strat(_i61);
        for (int _i62 = 1; _i62 <= nbox; ++_i62)
          wvol(_i62, imode) = 0.0;
        { const int _e63 = (*ncp);
        for (icp = 1; icp <= _e63; ++icp) {
          if (component(imode, icp)) {
            if (soluble(icp)) {
              for (int _i64 = 1; _i64 <= nbox; ++_i64)
                if ((mask_sol(_i64))) pvol(_i64, imode, icp) = ((md(_i64, imode, icp) * mm_ovravc(icp)) / rhosol(_i64));
              for (int _i65 = 1; _i65 <= nbox; ++_i65)
                if ((mask_sol(_i65))) wvol(_i65, imode) = (wvol(_i65, imode) + pvol(_i65, imode, icp));
              for (int _i66 = 1; _i66 <= nbox; ++_i66)
                if (!(mask_sol(_i66))) pvol(_i66, imode, icp) = (dvol(_i66, imode) * mfrac_0(imode, icp));
              for (int _i67 = 1; _i67 <= nbox; ++_i67)
                if ((mask_nosol(_i67))) pvol(_i67, imode, icp) = 0.0;
            } else {
              for (int _i68 = 1; _i68 <= nbox; ++_i68)
                if ((mask(_i68))) pvol(_i68, imode, icp) = (md(_i68, imode, icp) * mm_ovravcrhocp(icp));
              for (int _i69 = 1; _i69 <= nbox; ++_i69)
                if ((mask(_i69))) wvol(_i69, imode) = (wvol(_i69, imode) + pvol(_i69, imode, icp));
              for (int _i70 = 1; _i70 <= nbox; ++_i70)
                if (!(mask(_i70))) pvol(_i70, imode, icp) = (dvol(_i70, imode) * mfrac_0(imode, icp));
            }
          }
        } }
        for (int _i71 = 1; _i71 <= nbox; ++_i71)
          if ((mask_sol(_i71))) pvol_wat(_i71, imode) = ((mdwat(_i71, imode) * mmwovravc) / rhosol(_i71));
        for (int _i72 = 1; _i72 <= nbox; ++_i72)
          if ((mask_sol(_i72))) wvol(_i72, imode) = (wvol(_i72, imode) + pvol_wat(_i72, imode));
        for (int _i73 = 1; _i73 <= nbox; ++_i73)
          if ((mask_sol(_i73))) rhopar(_i73, imode) = (rhotmp2(_i73) / denom2(_i73));
        for (int _i74 = 1; _i74 <= nbox; ++_i74)
          if (!(mask_sol(_i74))) pvol_wat(_i74, imode) = 0.0;
        for (int _i75 = 1; _i75 <= nbox; ++_i75)
          if (!(mask_sol(_i75))) wvol(_i75, imode) = dvol(_i75, imode);
        for (int _i76 = 1; _i76 <= nbox; ++_i76)
          if (!(mask_sol(_i76))) rhopar(_i76, imode) = rho_so4;
      } else {
        for (int _i77 = 1; _i77 <= nbox; ++_i77)
          pvol_wat(_i77, imode) = 0.0;
        for (int _i78 = 1; _i78 <= nbox; ++_i78)
          wvol(_i78, imode) = dvol(_i78, imode);
        for (int _i79 = 1; _i79 <= nbox; ++_i79)
          mdwat(_i79, imode) = 0.0;
        { const int _e80 = (*ncp);
        for (icp = 1; icp <= _e80; ++icp) {
          if (component(imode, icp)) {
            for (int _i81 = 1; _i81 <= nbox; ++_i81)
              pvol(_i81, imode, icp) = (md(_i81, imode, icp) * mm_ovravcrhocp(icp));
          }
        } }
        for (int _i82 = 1; _i82 <= nbox; ++_i82)
          rhotmp2(_i82) = 0.0;
        for (int _i83 = 1; _i83 <= nbox; ++_i83)
          denom2(_i83) = 0.0;
        { const int _e84 = (*ncp);
        for (icp = 1; icp <= _e84; ++icp) {
          if (component(imode, icp)) {
            for (int _i85 = 1; _i85 <= nbox; ++_i85)
              if ((mask(_i85))) rhotmp2(_i85) = (rhotmp2(_i85) + (md(_i85, imode, icp) * mm_rhocp(icp)));
            for (int _i86 = 1; _i86 <= nbox; ++_i86)
              if ((mask(_i86))) denom2(_i86) = (denom2(_i86) + (md(_i86, imode, icp) * mm(icp)));
          }
        } }
        for (int _i87 = 1; _i87 <= nbox; ++_i87)
          if ((mask(_i87))) rhopar(_i87, imode) = (rhotmp2(_i87) / denom2(_i87));
        for (int _i88 = 1; _i88 <= nbox; ++_i88)
          if (!(mask(_i88))) rhopar(_i88, imode) = rho_so4;
      }
    } else {
      for (int _i89 = 1; _i89 <= nbox; ++_i89)
        pvol_wat(_i89, imode) = 0.0;
      for (int _i90 = 1; _i90 <= nbox; ++_i90)
        wvol(_i90, imode) = dvol(_i90, imode);
      for (int _i91 = 1; _i91 <= nbox; ++_i91)
        mdwat(_i91, imode) = 0.0;
      for (int _i92 = 1; _i92 <= nbox; ++_i92)
        rhopar(_i92, imode) = rho_so4;
      { const int _e93 = (*ncp);
      for (icp = 1; icp <= _e93; ++icp) {
        if (component(imode, icp)) {
          for (int _i94 = 1; _i94 <= nbox; ++_i94)
            pvol(_i94, imode, icp) = (dvol(_i94, imode) * mfrac_0(imode, icp));
        }
      } }
    }
  } }
  { const int _e95 = nmodes;
  for (imode = 1; imode <= _e95; ++imode) {
    for (int _i96 = 1; _i96 <= nbox; ++_i96)
      tmp1(_i96, imode) = (sixovrpix(imode) * wvol(_i96, imode));
  } }
  cubrt_v((nmodes * nbox), ptr(tmp1), ptr(wetdp));
  { const int _e97 = nmodes;
  for (imode = 1; imode <= _e97; ++imode) {
    if ((!mode(imode))) {
      for (int _i98 = 1; _i98 <= nbox; ++_i98)
        wetdp(_i98, imode) = drydp(_i98, imode);
    }
  } }
  { const int _e99 = nmodes;
  for (imode = 1; imode <= _e99; ++imode) {
    if ((((((([&]() { double _sum101 = std::numeric_limits<double>::infinity(); for (int _i100 = 1; _i100 <= nbox; ++_i100)  _sum101 = fmin2(_sum101, (wetdp(_i100, imode))); return _sum101; }() <= 0.0)) || (([&]() { double _sum103 = std::numeric_limits<double>::infinity(); for (int _i102 = 1; _i102 <= nbox; ++_i102)  _sum103 = fmin2(_sum103, (drydp(_i102, imode))); return _sum103; }() <= 0.0))) || (([&]() { double _sum105 = std::numeric_limits<double>::infinity(); for (int _i104 = 1; _i104 <= nbox; ++_i104)  _sum105 = fmin2(_sum105, (wvol(_i104, imode))); return _sum105; }() <= 0.0))) || (([&]() { double _sum107 = std::numeric_limits<double>::infinity(); for (int _i106 = 1; _i106 <= nbox; ++_i106)  _sum107 = fmin2(_sum107, (dvol(_i106, imode))); return _sum107; }() <= 0.0))) || (([&]() { double _sum109 = std::numeric_limits<double>::infinity(); for (int _i108 = 1; _i108 <= nbox; ++_i108)  _sum109 = fmin2(_sum109, (rhopar(_i108, imode))); return _sum109; }() <= 0.0)))) {
      throw std::runtime_error("ukca_volume_mode: lines 721-888 not ported (not run in the BOMEX reference)");
    }
  } }
  if ((glomap_config.l_fix_neg_pvol_wat || l_glomap_clim_radaer)) {
    { const int _e110 = nmodes;
    for (imode = 1; imode <= _e110; ++imode) {
      if (((([&]() { double _sum112 = std::numeric_limits<double>::infinity(); for (int _i111 = 1; _i111 <= nbox; ++_i111)  _sum112 = fmin2(_sum112, (pvol_wat(_i111, imode))); return _sum112; }() < 0.0)) || (([&]() { double _sum114 = std::numeric_limits<double>::infinity(); for (int _i113 = 1; _i113 <= nbox; ++_i113)  _sum114 = fmin2(_sum114, (mdwat(_i113, imode))); return _sum114; }() < 0.0)))) {
        throw std::runtime_error("ukca_volume_mode: lines 897-906 not ported (not run in the BOMEX reference)");
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
