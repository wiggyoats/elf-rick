// ukca_coagwithnucl (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_coagwithnucl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_setup_indices.hpp"
#include "physics/ukca/gen/ukca_solvecoagnucl_v.hpp"
#include "physics/ukca/gen/ukca_mode_check_artefacts_mod.hpp"

namespace lfric::physics::uk {

// ukca_coagwithnucl (ukca_coagwithnucl.f90 lines 48-912)
void ukca_coagwithnucl(int nbox, int nchemg, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* delgc_nucl_p, double dtz, double* ageterm2_p, int intraoff, int interoff, double* bud_aer_mas_p, double* kii_arr_p, double* kij_arr_p, int iextra_checks) {
  using ukca_constants::nmol;
  using ukca_constants::conc_eps;
  using ukca_constants::dn_eps;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nmodes_sol;
  using ukca_mode_setup::nmodes_ins;
  using ukca_mode_setup::coag_mode;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_setup_indices::nmascoagsuintr12;
  using ukca_setup_indices::nmascoagocintr12;
  using ukca_setup_indices::nmascoagsointr12;
  using ukca_setup_indices::nmascoagsuintr13;
  using ukca_setup_indices::nmascoagocintr13;
  using ukca_setup_indices::nmascoagsointr13;
  using ukca_setup_indices::nmascoagsuintr14;
  using ukca_setup_indices::nmascoagocintr14;
  using ukca_setup_indices::nmascoagsointr14;
  using ukca_setup_indices::nmascoagsuintr15;
  using ukca_setup_indices::nmascoagocintr15;
  using ukca_setup_indices::nmascoagsointr15;
  using ukca_setup_indices::nmascoagsuintr16;
  using ukca_setup_indices::nmascoagocintr16;
  using ukca_setup_indices::nmascoagsointr16;
  using ukca_setup_indices::nmascoagsuintr17;
  using ukca_setup_indices::nmascoagocintr17;
  using ukca_setup_indices::nmascoagsointr17;
  using ukca_setup_indices::nmascoagsuintr23;
  using ukca_setup_indices::nmascoagbcintr23;
  using ukca_setup_indices::nmascoagocintr23;
  using ukca_setup_indices::nmascoagsointr23;
  using ukca_setup_indices::nmascoagsuintr24;
  using ukca_setup_indices::nmascoagbcintr24;
  using ukca_setup_indices::nmascoagocintr24;
  using ukca_setup_indices::nmascoagsointr24;
  using ukca_setup_indices::nmascoagsuintr34;
  using ukca_setup_indices::nmascoagbcintr34;
  using ukca_setup_indices::nmascoagocintr34;
  using ukca_setup_indices::nmascoagssintr34;
  using ukca_setup_indices::nmascoagsointr34;
  using ukca_setup_indices::nmascoagduintr34;
  using ukca_setup_indices::nmascoagbcintr53;
  using ukca_setup_indices::nmascoagocintr53;
  using ukca_setup_indices::nmascoagbcintr54;
  using ukca_setup_indices::nmascoagocintr54;
  using ukca_setup_indices::nmascoagduintr64;
  using ukca_setup_indices::nmascoagntintr23;
  using ukca_setup_indices::nmascoagntintr24;
  using ukca_setup_indices::nmascoagntintr34;
  using ukca_setup_indices::nmascoagnhintr23;
  using ukca_setup_indices::nmascoagnhintr24;
  using ukca_setup_indices::nmascoagnhintr34;
  using ukca_setup_indices::nmascoagnnintr34;
  using ukca_setup_indices::nmascoagmpintr23;
  using ukca_setup_indices::nmascoagmpintr24;
  using ukca_setup_indices::nmascoagmpintr34;
  using ukca_setup_indices::nmascoagmpintr53;
  using ukca_setup_indices::nmascoagmpintr54;
  using ukca_setup_indices::nmascoagmpintr64;
  using ukca_setup_indices::mh2so4;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V2<double> delgc_nucl{delgc_nucl_p, 1, (nbox), 1, (nchemg)};
  V4<double> ageterm2{ageterm2_p, 1, (nbox), 1, (nmodes_sol), 1, (nmodes_ins), 1, (glomap_variables.ncp)};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  V2<double> kii_arr{kii_arr_p, 1, (nbox), 1, (nmodes)};
  V3<double> kij_arr{kij_arr_p, 1, (nbox), 1, (nmodes), 1, (nmodes)};
  const double xxx_eps = 1.0e-3;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_COAGWITHNUCL";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int jmode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int jcp = uninit_value<int>();
  [[maybe_unused]] A1<lg> mask1(1, nbox);
  [[maybe_unused]] A1<lg> mask1a(1, nbox);
  [[maybe_unused]] A1<lg> mask2(1, nbox);
  [[maybe_unused]] A1<lg> mask3(1, nbox);
  [[maybe_unused]] A1<lg> mask4(1, nbox);
  [[maybe_unused]] A2<double> ndold(1, nbox, 1, nmodes);
  [[maybe_unused]] A1<double> ndold_v(1, nbox);
  [[maybe_unused]] A1<double> deln(1, nbox);
  [[maybe_unused]] A3<double> mdold(1, nbox, 1, glomap_variables.ncp, 1, nmodes);
  [[maybe_unused]] A4<double> mtran(1, nbox, 1, glomap_variables.ncp, 1, nmodes, 1, nmodes);
  [[maybe_unused]] A3<double> mtranfmi(1, nbox, 1, nmodes, 1, glomap_variables.ncp);
  [[maybe_unused]] A3<double> mtrantoi(1, nbox, 1, nmodes, 1, glomap_variables.ncp);
  [[maybe_unused]] A1<double> mtrannet(1, nbox);
  [[maybe_unused]] A1<double> mdcpold(1, nbox);
  [[maybe_unused]] A1<double> mdcpnew(1, nbox);
  [[maybe_unused]] A1<double> a(1, nbox);
  [[maybe_unused]] A1<double> b(1, nbox);
  [[maybe_unused]] A1<double> c(1, nbox);
  [[maybe_unused]] A1<double> bterm(1, nbox);
  [[maybe_unused]] A1<double> kii(1, nbox);
  [[maybe_unused]] A1<double> kij(1, nbox);
  [[maybe_unused]] A1<double> xxx(1, nbox);
  [[maybe_unused]] A1<double> delh2so4_nucl(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mfrac_0 = glomap_variables.mfrac_0.view();
  mmid = glomap_variables.mmid.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  topmode = &glomap_variables.topmode;
  for (int _i4 = 1; _i4 <= glomap_variables.ncp; ++_i4)
    for (int _i3 = 1; _i3 <= nmodes_ins; ++_i3)
      for (int _i2 = 1; _i2 <= nmodes_sol; ++_i2)
        for (int _i1 = 1; _i1 <= nbox; ++_i1)
          ageterm2(_i1, _i2, _i3, _i4) = 0.0;
  if ((mh2so4 > 0)) {
    for (int _i5 = 1; _i5 <= nbox; ++_i5)
      delh2so4_nucl(_i5) = delgc_nucl(_i5, mh2so4);
  } else {
    for (int _i6 = 1; _i6 <= nbox; ++_i6)
      delh2so4_nucl(_i6) = 0.0;
  }
  for (int _i7 = 1; _i7 <= nbox; ++_i7)
    bterm(_i7) = 0.0;
  { const int _e8 = nmodes;
  for (imode = 1; imode <= _e8; ++imode) {
    for (int _i9 = 1; _i9 <= nbox; ++_i9)
      ndold(_i9, imode) = nd(_i9, imode);
    { const int _e10 = (*ncp);
    for (icp = 1; icp <= _e10; ++icp) {
      for (int _i11 = 1; _i11 <= nbox; ++_i11)
        mdold(_i11, icp, imode) = md(_i11, imode, icp);
    } }
  } }
  for (int _i15 = 1; _i15 <= nmodes; ++_i15)
    for (int _i14 = 1; _i14 <= nmodes; ++_i14)
      for (int _i13 = 1; _i13 <= glomap_variables.ncp; ++_i13)
        for (int _i12 = 1; _i12 <= nbox; ++_i12)
          mtran(_i12, _i13, _i14, _i15) = 0.0;
  { const int _e16 = mode_cor_sol;
  for (imode = mode_nuc_sol; imode <= _e16; ++imode) {
    if (mode(imode)) {
      for (int _i17 = 1; _i17 <= nbox; ++_i17)
        kii(_i17) = kii_arr(_i17, imode);
      for (int _i18 = 1; _i18 <= nbox; ++_i18)
        a(_i18) = 0.0;
      for (int _i19 = 1; _i19 <= nbox; ++_i19)
        b(_i19) = 0.0;
      for (int _i20 = 1; _i20 <= nbox; ++_i20)
        c(_i20) = 0.0;
      for (int _i21 = 1; _i21 <= nbox; ++_i21)
        mask1(_i21) = ((ndold(_i21, imode) > num_eps(imode)));
      if ((intraoff != 1)) {
        for (int _i22 = 1; _i22 <= nbox; ++_i22)
          if ((mask1(_i22))) a(_i22) = (-(0.5 * kii(_i22)));
      }
      { const int _e23 = mode_cor_sol;
      for (jmode = ((imode + 1)); jmode <= _e23; ++jmode) {
        if (mode(jmode)) {
          for (int _i24 = 1; _i24 <= nbox; ++_i24)
            kij(_i24) = kij_arr(_i24, imode, jmode);
          for (int _i25 = 1; _i25 <= nbox; ++_i25)
            mask2(_i25) = (((ndold(_i25, imode) > num_eps(imode))) && ((ndold(_i25, jmode) > num_eps(jmode))));
          if ((interoff != 1)) {
            for (int _i26 = 1; _i26 <= nbox; ++_i26)
              if ((mask2(_i26))) bterm(_i26) = (-(kij(_i26) * ndold(_i26, jmode)));
            for (int _i27 = 1; _i27 <= nbox; ++_i27)
              if ((mask2(_i27))) b(_i27) = (b(_i27) + bterm(_i27));
          }
          for (int _i28 = 1; _i28 <= nbox; ++_i28)
            xxx(_i28) = (-(bterm(_i28) * dtz));
          for (int _i29 = 1; _i29 <= nbox; ++_i29)
            mask4(_i29) = (std::abs(xxx(_i29)) > xxx_eps);
          { const int _e30 = (*ncp);
          for (icp = 1; icp <= _e30; ++icp) {
            if (component(jmode, icp)) {
              for (int _i31 = 1; _i31 <= nbox; ++_i31)
                if (((mask4(_i31) && mask2(_i31)))) mtran(_i31, icp, imode, jmode) = ((mdold(_i31, icp, imode) * ndold(_i31, imode)) * ((1.0 - std::exp((-xxx(_i31))))));
              for (int _i32 = 1; _i32 <= nbox; ++_i32)
                if (((((!mask4(_i32))) && mask2(_i32)))) mtran(_i32, icp, imode, jmode) = ((mdold(_i32, icp, imode) * ndold(_i32, imode)) * xxx(_i32));
            }
          } }
        }
      } }
      { const int _e33 = (*topmode);
      for (jmode = ((imode + 4)); jmode <= _e33; ++jmode) {
        if (mode(jmode)) {
          for (int _i34 = 1; _i34 <= nbox; ++_i34)
            kij(_i34) = kij_arr(_i34, imode, jmode);
          for (int _i35 = 1; _i35 <= nbox; ++_i35)
            mask2(_i35) = (((ndold(_i35, imode) > num_eps(imode))) && ((ndold(_i35, jmode) > num_eps(jmode))));
          if ((interoff != 1)) {
            for (int _i36 = 1; _i36 <= nbox; ++_i36)
              if ((mask2(_i36))) bterm(_i36) = (-(kij(_i36) * ndold(_i36, jmode)));
            for (int _i37 = 1; _i37 <= nbox; ++_i37)
              if ((mask2(_i37))) b(_i37) = (b(_i37) + bterm(_i37));
          }
          for (int _i38 = 1; _i38 <= nbox; ++_i38)
            xxx(_i38) = (-(bterm(_i38) * dtz));
          for (int _i39 = 1; _i39 <= nbox; ++_i39)
            mask4(_i39) = (std::abs(xxx(_i39)) > xxx_eps);
          { const int _e40 = (*ncp);
          for (icp = 1; icp <= _e40; ++icp) {
            for (int _i41 = 1; _i41 <= nbox; ++_i41)
              if (((mask4(_i41) && mask2(_i41)))) mtran(_i41, icp, imode, jmode) = ((mdold(_i41, icp, imode) * ndold(_i41, imode)) * ((1.0 - std::exp((-xxx(_i41))))));
            for (int _i42 = 1; _i42 <= nbox; ++_i42)
              if (((((!mask4(_i42))) && mask2(_i42)))) mtran(_i42, icp, imode, jmode) = ((mdold(_i42, icp, imode) * ndold(_i42, imode)) * xxx(_i42));
          } }
        }
      } }
      { const int _e43 = (*ncp);
      for (icp = 1; icp <= _e43; ++icp) {
        if (component(imode, icp)) {
          for (int _i44 = 1; _i44 <= nbox; ++_i44)
            if (((!mask1(_i44)))) md(_i44, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
        }
      } }
      for (int _i45 = 1; _i45 <= nbox; ++_i45)
        if (((!mask1(_i45)))) mdt(_i45, imode) = mmid(imode);
      if ((imode == mode_nuc_sol)) {
        for (int _i46 = 1; _i46 <= nbox; ++_i46)
          if (((delh2so4_nucl(_i46) > conc_eps))) c(_i46) = ((delh2so4_nucl(_i46) / dtz) / nmol);
      }
      for (int _i47 = 1; _i47 <= nbox; ++_i47)
        mask1a(_i47) = (mask1(_i47) || ((((imode == mode_nuc_sol)) && ((delh2so4_nucl(_i47) > conc_eps)))));
      for (int _i48 = 1; _i48 <= nbox; ++_i48)
        ndold_v(_i48) = ndold(_i48, imode);
      ukca_solvecoagnucl_v(nbox, ptr(mask1a), ptr(a), ptr(b), ptr(c), ptr(ndold_v), dtz, ptr(deln));
      for (int _i49 = 1; _i49 <= nbox; ++_i49)
        if (((std::abs(deln(_i49)) > dn_eps))) nd(_i49, imode) = (ndold(_i49, imode) + deln(_i49));
    }
  } }
  { const int _e50 = (*topmode);
  for (imode = mode_ait_insol; imode <= _e50; ++imode) {
    if (mode(imode)) {
      for (int _i53 = 1; _i53 <= glomap_variables.ncp; ++_i53)
        for (int _i52 = 1; _i52 <= nmodes_sol; ++_i52)
          for (int _i51 = 1; _i51 <= nbox; ++_i51)
            ageterm2(_i51, _i52, (imode - 4), _i53) = 0.0;
      { const int _e54 = mode_cor_sol;
      for (jmode = mode_nuc_sol; jmode <= _e54; ++jmode) {
        if (mode(jmode)) {
          { const int _e55 = (*ncp);
          for (jcp = 1; jcp <= _e55; ++jcp) {
            if (component(jmode, jcp)) {
              for (int _i56 = 1; _i56 <= nbox; ++_i56)
                ageterm2(_i56, jmode, (imode - 4), jcp) = mtran(_i56, jcp, jmode, imode);
            }
          } }
        }
      } }
      for (int _i57 = 1; _i57 <= nbox; ++_i57)
        kii(_i57) = kii_arr(_i57, imode);
      for (int _i58 = 1; _i58 <= nbox; ++_i58)
        a(_i58) = 0.0;
      for (int _i59 = 1; _i59 <= nbox; ++_i59)
        b(_i59) = 0.0;
      for (int _i60 = 1; _i60 <= nbox; ++_i60)
        c(_i60) = 0.0;
      for (int _i61 = 1; _i61 <= nbox; ++_i61)
        mask1(_i61) = ((ndold(_i61, imode) > num_eps(imode)));
      if ((intraoff != 1)) {
        for (int _i62 = 1; _i62 <= nbox; ++_i62)
          if ((mask1(_i62))) a(_i62) = (-(0.5 * kii(_i62)));
      }
      if ((imode < mode_cor_insol)) {
        { const int _e63 = mode_cor_sol;
        for (jmode = ((imode - 2)); jmode <= _e63; ++jmode) {
          if (mode(jmode)) {
            for (int _i64 = 1; _i64 <= nbox; ++_i64)
              kij(_i64) = kij_arr(_i64, imode, jmode);
            for (int _i65 = 1; _i65 <= nbox; ++_i65)
              mask2(_i65) = (((ndold(_i65, imode) > num_eps(imode))) && ((ndold(_i65, jmode) > num_eps(jmode))));
            if ((interoff != 1)) {
              for (int _i66 = 1; _i66 <= nbox; ++_i66)
                if ((mask2(_i66))) bterm(_i66) = (-(kij(_i66) * ndold(_i66, jmode)));
              for (int _i67 = 1; _i67 <= nbox; ++_i67)
                if ((mask2(_i67))) b(_i67) = (b(_i67) + bterm(_i67));
            }
            for (int _i68 = 1; _i68 <= nbox; ++_i68)
              xxx(_i68) = (-(bterm(_i68) * dtz));
            for (int _i69 = 1; _i69 <= nbox; ++_i69)
              mask4(_i69) = (std::abs(xxx(_i69)) > xxx_eps);
            { const int _e70 = (*ncp);
            for (icp = 1; icp <= _e70; ++icp) {
              if (component(imode, icp)) {
                for (int _i71 = 1; _i71 <= nbox; ++_i71)
                  if (((mask4(_i71) && mask2(_i71)))) mtran(_i71, icp, imode, jmode) = ((mdold(_i71, icp, imode) * ndold(_i71, imode)) * ((1.0 - std::exp((-xxx(_i71))))));
                for (int _i72 = 1; _i72 <= nbox; ++_i72)
                  if (((((!mask4(_i72))) && mask2(_i72)))) mtran(_i72, icp, imode, jmode) = ((mdold(_i72, icp, imode) * ndold(_i72, imode)) * xxx(_i72));
              }
            } }
          }
        } }
      }
      for (int _i73 = 1; _i73 <= nbox; ++_i73)
        ndold_v(_i73) = ndold(_i73, imode);
      ukca_solvecoagnucl_v(nbox, ptr(mask1), ptr(a), ptr(b), ptr(c), ptr(ndold_v), dtz, ptr(deln));
      for (int _i74 = 1; _i74 <= nbox; ++_i74)
        if (((mask1(_i74) && (std::abs(deln(_i74)) > dn_eps)))) nd(_i74, imode) = (ndold(_i74, imode) + deln(_i74));
      { const int _e75 = (*ncp);
      for (icp = 1; icp <= _e75; ++icp) {
        if (component(imode, icp)) {
          for (int _i76 = 1; _i76 <= nbox; ++_i76)
            if (((!mask1(_i76)))) md(_i76, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
        }
      } }
      for (int _i77 = 1; _i77 <= nbox; ++_i77)
        if (((!mask1(_i77)))) mdt(_i77, imode) = mmid(imode);
    }
  } }
  { const int _e78 = (*ncp);
  for (icp = 1; icp <= _e78; ++icp) {
    { const int _e79 = nmodes;
    for (imode = 1; imode <= _e79; ++imode) {
      for (int _i80 = 1; _i80 <= nbox; ++_i80)
        mtranfmi(_i80, imode, icp) = 0.0;
      for (int _i81 = 1; _i81 <= nbox; ++_i81)
        mtrantoi(_i81, imode, icp) = 0.0;
    } }
  } }
  { const int _e82 = nmodes;
  for (imode = 1; imode <= _e82; ++imode) {
    if (mode(imode)) {
      { const int _e83 = (*ncp);
      for (icp = 1; icp <= _e83; ++icp) {
        if (component(imode, icp)) {
          { const int _e84 = nmodes;
          for (jmode = 1; jmode <= _e84; ++jmode) {
            if (mode(jmode)) {
              for (int _i85 = 1; _i85 <= nbox; ++_i85)
                mtranfmi(_i85, imode, icp) = (mtranfmi(_i85, imode, icp) + mtran(_i85, icp, imode, jmode));
              for (int _i86 = 1; _i86 <= nbox; ++_i86)
                mtrantoi(_i86, coag_mode(imode, jmode), icp) = (mtrantoi(_i86, coag_mode(imode, jmode), icp) + mtran(_i86, icp, imode, jmode));
            }
          } }
        }
      } }
    }
  } }
  { const int _e87 = nmodes;
  for (imode = 1; imode <= _e87; ++imode) {
    if (mode(imode)) {
      for (int _i88 = 1; _i88 <= nbox; ++_i88)
        mask1(_i88) = ((nd(_i88, imode) > num_eps(imode)));
      for (int _i89 = 1; _i89 <= nbox; ++_i89)
        mdt(_i89, imode) = 0.0;
      for (int _i90 = 1; _i90 <= nbox; ++_i90)
        mtrannet(_i90) = 0.0;
      { const int _e91 = (*ncp);
      for (icp = 1; icp <= _e91; ++icp) {
        if (component(imode, icp)) {
          if ((imode == mode_nuc_sol)) {
            if ((icp == cp_su)) {
              for (int _i92 = 1; _i92 <= nbox; ++_i92)
                mtrannet(_i92) = ((mtrantoi(_i92, imode, icp) - mtranfmi(_i92, imode, icp)) + delh2so4_nucl(_i92));
            } else {
              for (int _i93 = 1; _i93 <= nbox; ++_i93)
                mtrannet(_i93) = (mtrantoi(_i93, imode, icp) - mtranfmi(_i93, imode, icp));
            }
          } else {
            for (int _i94 = 1; _i94 <= nbox; ++_i94)
              mtrannet(_i94) = (mtrantoi(_i94, imode, icp) - mtranfmi(_i94, imode, icp));
          }
          for (int _i95 = 1; _i95 <= nbox; ++_i95)
            mdcpold(_i95) = (ndold(_i95, imode) * mdold(_i95, icp, imode));
          for (int _i96 = 1; _i96 <= nbox; ++_i96)
            mdcpnew(_i96) = (mdcpold(_i96) + mtrannet(_i96));
          std::vector<char> _mask97(std::size_t(((nbox) - (1) + 1)));
          for (int _i98 = 1; _i98 <= nbox; ++_i98)
            _mask97[std::size_t((_i98 - (1)))] = ((mask1(_i98) && ((mdcpnew(_i98) < 0.0))));
          for (int _i99 = 1; _i99 <= nbox; ++_i99)
            if (_mask97[std::size_t((_i99 - (1)))]) nd(_i99, imode) = 0.0;
          for (int _i100 = 1; _i100 <= nbox; ++_i100)
            if (_mask97[std::size_t((_i100 - (1)))]) mask1(_i100) = false;
          for (int _i101 = 1; _i101 <= nbox; ++_i101)
            mask3(_i101) = (mask1(_i101) && ((mdcpnew(_i101) >= 0.0)));
          for (int _i102 = 1; _i102 <= nbox; ++_i102)
            if ((mask3(_i102))) md(_i102, imode, icp) = (mdcpnew(_i102) / nd(_i102, imode));
          for (int _i103 = 1; _i103 <= nbox; ++_i103)
            if ((mask3(_i103))) mdt(_i103, imode) = (mdt(_i103, imode) + md(_i103, imode, icp));
        }
      } }
      if ((iextra_checks > 1)) {
        ukca_mode_check_mdt(nbox, imode, ptr(mdt), ptr(md), ptr(nd), ptr(mask1));
      }
      { const int _e104 = (*ncp);
      for (icp = 1; icp <= _e104; ++icp) {
        if (component(imode, icp)) {
          for (int _i105 = 1; _i105 <= nbox; ++_i105)
            mask3(_i105) = ((mask1(_i105) && ((md(_i105, imode, icp) >= 0.0))));
          { const int _e106 = nmodes;
          for (jmode = 1; jmode <= _e106; ++jmode) {
            if (mode(jmode)) {
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_ait_sol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr12 > 0)))) {
                  for (int _i107 = 1; _i107 <= nbox; ++_i107)
                    if ((mask3(_i107))) bud_aer_mas(_i107, nmascoagsuintr12) = (bud_aer_mas(_i107, nmascoagsuintr12) + mtran(_i107, cp_su, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr12 > 0)))) {
                  for (int _i108 = 1; _i108 <= nbox; ++_i108)
                    if ((mask3(_i108))) bud_aer_mas(_i108, nmascoagocintr12) = (bud_aer_mas(_i108, nmascoagocintr12) + mtran(_i108, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr12 > 0)))) {
                  for (int _i109 = 1; _i109 <= nbox; ++_i109)
                    if ((mask3(_i109))) bud_aer_mas(_i109, nmascoagsointr12) = (bud_aer_mas(_i109, nmascoagsointr12) + mtran(_i109, cp_so, imode, jmode));
                }
              }
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_acc_sol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr13 > 0)))) {
                  for (int _i110 = 1; _i110 <= nbox; ++_i110)
                    if ((mask3(_i110))) bud_aer_mas(_i110, nmascoagsuintr13) = (bud_aer_mas(_i110, nmascoagsuintr13) + mtran(_i110, cp_su, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr13 > 0)))) {
                  for (int _i111 = 1; _i111 <= nbox; ++_i111)
                    if ((mask3(_i111))) bud_aer_mas(_i111, nmascoagocintr13) = (bud_aer_mas(_i111, nmascoagocintr13) + mtran(_i111, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr13 > 0)))) {
                  for (int _i112 = 1; _i112 <= nbox; ++_i112)
                    if ((mask3(_i112))) bud_aer_mas(_i112, nmascoagsointr13) = (bud_aer_mas(_i112, nmascoagsointr13) + mtran(_i112, cp_so, imode, jmode));
                }
              }
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_cor_sol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr14 > 0)))) {
                  for (int _i113 = 1; _i113 <= nbox; ++_i113)
                    if ((mask3(_i113))) bud_aer_mas(_i113, nmascoagsuintr14) = (bud_aer_mas(_i113, nmascoagsuintr14) + mtran(_i113, cp_su, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr14 > 0)))) {
                  for (int _i114 = 1; _i114 <= nbox; ++_i114)
                    if ((mask3(_i114))) bud_aer_mas(_i114, nmascoagocintr14) = (bud_aer_mas(_i114, nmascoagocintr14) + mtran(_i114, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr14 > 0)))) {
                  for (int _i115 = 1; _i115 <= nbox; ++_i115)
                    if ((mask3(_i115))) bud_aer_mas(_i115, nmascoagsointr14) = (bud_aer_mas(_i115, nmascoagsointr14) + mtran(_i115, cp_so, imode, jmode));
                }
              }
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_ait_insol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr15 > 0)))) {
                  for (int _i116 = 1; _i116 <= nbox; ++_i116)
                    if ((mask3(_i116))) bud_aer_mas(_i116, nmascoagsuintr15) = (bud_aer_mas(_i116, nmascoagsuintr15) + mtran(_i116, cp_su, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr15 > 0)))) {
                  for (int _i117 = 1; _i117 <= nbox; ++_i117)
                    if ((mask3(_i117))) bud_aer_mas(_i117, nmascoagocintr15) = (bud_aer_mas(_i117, nmascoagocintr15) + mtran(_i117, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr15 > 0)))) {
                  for (int _i118 = 1; _i118 <= nbox; ++_i118)
                    if ((mask3(_i118))) bud_aer_mas(_i118, nmascoagsointr15) = (bud_aer_mas(_i118, nmascoagsointr15) + mtran(_i118, cp_so, imode, jmode));
                }
              }
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_acc_insol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr16 > 0)))) {
                  for (int _i119 = 1; _i119 <= nbox; ++_i119)
                    if ((mask3(_i119))) bud_aer_mas(_i119, nmascoagsuintr16) = (bud_aer_mas(_i119, nmascoagsuintr16) + mtran(_i119, cp_su, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr16 > 0)))) {
                  for (int _i120 = 1; _i120 <= nbox; ++_i120)
                    if ((mask3(_i120))) bud_aer_mas(_i120, nmascoagocintr16) = (bud_aer_mas(_i120, nmascoagocintr16) + mtran(_i120, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr16 > 0)))) {
                  for (int _i121 = 1; _i121 <= nbox; ++_i121)
                    if ((mask3(_i121))) bud_aer_mas(_i121, nmascoagsointr16) = (bud_aer_mas(_i121, nmascoagsointr16) + mtran(_i121, cp_so, imode, jmode));
                }
              }
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_cor_insol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr17 > 0)))) {
                  for (int _i122 = 1; _i122 <= nbox; ++_i122)
                    if ((mask3(_i122))) bud_aer_mas(_i122, nmascoagsuintr17) = (bud_aer_mas(_i122, nmascoagsuintr17) + mtran(_i122, cp_su, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr17 > 0)))) {
                  for (int _i123 = 1; _i123 <= nbox; ++_i123)
                    if ((mask3(_i123))) bud_aer_mas(_i123, nmascoagocintr17) = (bud_aer_mas(_i123, nmascoagocintr17) + mtran(_i123, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr17 > 0)))) {
                  for (int _i124 = 1; _i124 <= nbox; ++_i124)
                    if ((mask3(_i124))) bud_aer_mas(_i124, nmascoagsointr17) = (bud_aer_mas(_i124, nmascoagsointr17) + mtran(_i124, cp_so, imode, jmode));
                }
              }
              if ((((imode == mode_nuc_sol)) && ((jmode == mode_sup_insol)))) {
                throw std::runtime_error("ukca_coagwithnucl: lines 704-718 not ported (not run in the BOMEX reference)");
              }
              if ((((imode == mode_ait_sol)) && ((jmode == mode_acc_sol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr23 > 0)))) {
                  for (int _i125 = 1; _i125 <= nbox; ++_i125)
                    if ((mask3(_i125))) bud_aer_mas(_i125, nmascoagsuintr23) = (bud_aer_mas(_i125, nmascoagsuintr23) + mtran(_i125, cp_su, imode, jmode));
                }
                if ((((icp == cp_bc)) && ((nmascoagbcintr23 > 0)))) {
                  for (int _i126 = 1; _i126 <= nbox; ++_i126)
                    if ((mask3(_i126))) bud_aer_mas(_i126, nmascoagbcintr23) = (bud_aer_mas(_i126, nmascoagbcintr23) + mtran(_i126, cp_bc, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr23 > 0)))) {
                  for (int _i127 = 1; _i127 <= nbox; ++_i127)
                    if ((mask3(_i127))) bud_aer_mas(_i127, nmascoagocintr23) = (bud_aer_mas(_i127, nmascoagocintr23) + mtran(_i127, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr23 > 0)))) {
                  for (int _i128 = 1; _i128 <= nbox; ++_i128)
                    if ((mask3(_i128))) bud_aer_mas(_i128, nmascoagsointr23) = (bud_aer_mas(_i128, nmascoagsointr23) + mtran(_i128, cp_so, imode, jmode));
                }
                if ((((icp == cp_no3)) && ((nmascoagntintr23 > 0)))) {
                  for (int _i129 = 1; _i129 <= nbox; ++_i129)
                    if ((mask3(_i129))) bud_aer_mas(_i129, nmascoagntintr23) = (bud_aer_mas(_i129, nmascoagntintr23) + mtran(_i129, cp_no3, imode, jmode));
                }
                if ((((icp == cp_nh4)) && ((nmascoagnhintr23 > 0)))) {
                  for (int _i130 = 1; _i130 <= nbox; ++_i130)
                    if ((mask3(_i130))) bud_aer_mas(_i130, nmascoagnhintr23) = (bud_aer_mas(_i130, nmascoagnhintr23) + mtran(_i130, cp_nh4, imode, jmode));
                }
                if ((((icp == cp_mp)) && ((nmascoagmpintr23 > 0)))) {
                  for (int _i131 = 1; _i131 <= nbox; ++_i131)
                    if ((mask3(_i131))) bud_aer_mas(_i131, nmascoagmpintr23) = (bud_aer_mas(_i131, nmascoagmpintr23) + mtran(_i131, cp_mp, imode, jmode));
                }
              }
              if ((((imode == mode_ait_sol)) && ((jmode == mode_cor_sol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr24 > 0)))) {
                  for (int _i132 = 1; _i132 <= nbox; ++_i132)
                    if ((mask3(_i132))) bud_aer_mas(_i132, nmascoagsuintr24) = (bud_aer_mas(_i132, nmascoagsuintr24) + mtran(_i132, cp_su, imode, jmode));
                }
                if ((((icp == cp_bc)) && ((nmascoagbcintr24 > 0)))) {
                  for (int _i133 = 1; _i133 <= nbox; ++_i133)
                    if ((mask3(_i133))) bud_aer_mas(_i133, nmascoagbcintr24) = (bud_aer_mas(_i133, nmascoagbcintr24) + mtran(_i133, cp_bc, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr24 > 0)))) {
                  for (int _i134 = 1; _i134 <= nbox; ++_i134)
                    if ((mask3(_i134))) bud_aer_mas(_i134, nmascoagocintr24) = (bud_aer_mas(_i134, nmascoagocintr24) + mtran(_i134, cp_oc, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr24 > 0)))) {
                  for (int _i135 = 1; _i135 <= nbox; ++_i135)
                    if ((mask3(_i135))) bud_aer_mas(_i135, nmascoagsointr24) = (bud_aer_mas(_i135, nmascoagsointr24) + mtran(_i135, cp_so, imode, jmode));
                }
                if ((((icp == cp_no3)) && ((nmascoagntintr24 > 0)))) {
                  for (int _i136 = 1; _i136 <= nbox; ++_i136)
                    if ((mask3(_i136))) bud_aer_mas(_i136, nmascoagntintr24) = (bud_aer_mas(_i136, nmascoagntintr24) + mtran(_i136, cp_no3, imode, jmode));
                }
                if ((((icp == cp_nh4)) && ((nmascoagnhintr24 > 0)))) {
                  for (int _i137 = 1; _i137 <= nbox; ++_i137)
                    if ((mask3(_i137))) bud_aer_mas(_i137, nmascoagnhintr24) = (bud_aer_mas(_i137, nmascoagnhintr24) + mtran(_i137, cp_nh4, imode, jmode));
                }
                if ((((icp == cp_mp)) && ((nmascoagmpintr24 > 0)))) {
                  for (int _i138 = 1; _i138 <= nbox; ++_i138)
                    if ((mask3(_i138))) bud_aer_mas(_i138, nmascoagmpintr24) = (bud_aer_mas(_i138, nmascoagmpintr24) + mtran(_i138, cp_mp, imode, jmode));
                }
              }
              if ((((imode == mode_acc_sol)) && ((jmode == mode_cor_sol)))) {
                if ((((icp == cp_su)) && ((nmascoagsuintr34 > 0)))) {
                  for (int _i139 = 1; _i139 <= nbox; ++_i139)
                    if ((mask3(_i139))) bud_aer_mas(_i139, nmascoagsuintr34) = (bud_aer_mas(_i139, nmascoagsuintr34) + mtran(_i139, cp_su, imode, jmode));
                }
                if ((((icp == cp_bc)) && ((nmascoagbcintr34 > 0)))) {
                  for (int _i140 = 1; _i140 <= nbox; ++_i140)
                    if ((mask3(_i140))) bud_aer_mas(_i140, nmascoagbcintr34) = (bud_aer_mas(_i140, nmascoagbcintr34) + mtran(_i140, cp_bc, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr34 > 0)))) {
                  for (int _i141 = 1; _i141 <= nbox; ++_i141)
                    if ((mask3(_i141))) bud_aer_mas(_i141, nmascoagocintr34) = (bud_aer_mas(_i141, nmascoagocintr34) + mtran(_i141, cp_oc, imode, jmode));
                }
                if ((((icp == cp_cl)) && ((nmascoagssintr34 > 0)))) {
                  for (int _i142 = 1; _i142 <= nbox; ++_i142)
                    if ((mask3(_i142))) bud_aer_mas(_i142, nmascoagssintr34) = (bud_aer_mas(_i142, nmascoagssintr34) + mtran(_i142, cp_cl, imode, jmode));
                }
                if ((((icp == cp_so)) && ((nmascoagsointr34 > 0)))) {
                  for (int _i143 = 1; _i143 <= nbox; ++_i143)
                    if ((mask3(_i143))) bud_aer_mas(_i143, nmascoagsointr34) = (bud_aer_mas(_i143, nmascoagsointr34) + mtran(_i143, cp_so, imode, jmode));
                }
                if ((((icp == cp_du)) && ((nmascoagduintr34 > 0)))) {
                  for (int _i144 = 1; _i144 <= nbox; ++_i144)
                    if ((mask3(_i144))) bud_aer_mas(_i144, nmascoagduintr34) = (bud_aer_mas(_i144, nmascoagduintr34) + mtran(_i144, cp_du, imode, jmode));
                }
                if ((((icp == cp_no3)) && ((nmascoagntintr34 > 0)))) {
                  for (int _i145 = 1; _i145 <= nbox; ++_i145)
                    if ((mask3(_i145))) bud_aer_mas(_i145, nmascoagntintr34) = (bud_aer_mas(_i145, nmascoagntintr34) + mtran(_i145, cp_no3, imode, jmode));
                }
                if ((((icp == cp_nh4)) && ((nmascoagnhintr34 > 0)))) {
                  for (int _i146 = 1; _i146 <= nbox; ++_i146)
                    if ((mask3(_i146))) bud_aer_mas(_i146, nmascoagnhintr34) = (bud_aer_mas(_i146, nmascoagnhintr34) + mtran(_i146, cp_nh4, imode, jmode));
                }
                if ((((icp == cp_nn)) && ((nmascoagnnintr34 > 0)))) {
                  for (int _i147 = 1; _i147 <= nbox; ++_i147)
                    if ((mask3(_i147))) bud_aer_mas(_i147, nmascoagnnintr34) = (bud_aer_mas(_i147, nmascoagnnintr34) + mtran(_i147, cp_nn, imode, jmode));
                }
                if ((((icp == cp_mp)) && ((nmascoagmpintr34 > 0)))) {
                  for (int _i148 = 1; _i148 <= nbox; ++_i148)
                    if ((mask3(_i148))) bud_aer_mas(_i148, nmascoagmpintr34) = (bud_aer_mas(_i148, nmascoagmpintr34) + mtran(_i148, cp_mp, imode, jmode));
                }
              }
              if ((((imode == mode_ait_insol)) && ((jmode == mode_acc_sol)))) {
                if ((((icp == cp_bc)) && ((nmascoagbcintr53 > 0)))) {
                  for (int _i149 = 1; _i149 <= nbox; ++_i149)
                    if ((mask3(_i149))) bud_aer_mas(_i149, nmascoagbcintr53) = (bud_aer_mas(_i149, nmascoagbcintr53) + mtran(_i149, cp_bc, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr53 > 0)))) {
                  for (int _i150 = 1; _i150 <= nbox; ++_i150)
                    if ((mask3(_i150))) bud_aer_mas(_i150, nmascoagocintr53) = (bud_aer_mas(_i150, nmascoagocintr53) + mtran(_i150, cp_oc, imode, jmode));
                }
                if ((((icp == cp_mp)) && ((nmascoagmpintr53 > 0)))) {
                  for (int _i151 = 1; _i151 <= nbox; ++_i151)
                    if ((mask3(_i151))) bud_aer_mas(_i151, nmascoagmpintr53) = (bud_aer_mas(_i151, nmascoagmpintr53) + mtran(_i151, cp_mp, imode, jmode));
                }
              }
              if ((((imode == mode_ait_insol)) && ((jmode == mode_cor_sol)))) {
                if ((((icp == cp_bc)) && ((nmascoagbcintr54 > 0)))) {
                  for (int _i152 = 1; _i152 <= nbox; ++_i152)
                    if ((mask3(_i152))) bud_aer_mas(_i152, nmascoagbcintr54) = (bud_aer_mas(_i152, nmascoagbcintr54) + mtran(_i152, cp_bc, imode, jmode));
                }
                if ((((icp == cp_oc)) && ((nmascoagocintr54 > 0)))) {
                  for (int _i153 = 1; _i153 <= nbox; ++_i153)
                    if ((mask3(_i153))) bud_aer_mas(_i153, nmascoagocintr54) = (bud_aer_mas(_i153, nmascoagocintr54) + mtran(_i153, cp_oc, imode, jmode));
                }
                if ((((icp == cp_mp)) && ((nmascoagmpintr54 > 0)))) {
                  for (int _i154 = 1; _i154 <= nbox; ++_i154)
                    if ((mask3(_i154))) bud_aer_mas(_i154, nmascoagmpintr54) = (bud_aer_mas(_i154, nmascoagmpintr54) + mtran(_i154, cp_mp, imode, jmode));
                }
              }
              if ((((imode == mode_acc_insol)) && ((jmode == mode_cor_sol)))) {
                if ((((icp == cp_du)) && ((nmascoagduintr64 > 0)))) {
                  for (int _i155 = 1; _i155 <= nbox; ++_i155)
                    if ((mask3(_i155))) bud_aer_mas(_i155, nmascoagduintr64) = (bud_aer_mas(_i155, nmascoagduintr64) + mtran(_i155, cp_du, imode, jmode));
                }
                if ((((icp == cp_mp)) && ((nmascoagmpintr64 > 0)))) {
                  for (int _i156 = 1; _i156 <= nbox; ++_i156)
                    if ((mask3(_i156))) bud_aer_mas(_i156, nmascoagmpintr64) = (bud_aer_mas(_i156, nmascoagmpintr64) + mtran(_i156, cp_mp, imode, jmode));
                }
              }
            }
          } }
        }
      } }
      { const int _e157 = (*ncp);
      for (icp = 1; icp <= _e157; ++icp) {
        if (component(imode, icp)) {
          for (int _i158 = 1; _i158 <= nbox; ++_i158)
            if (((!mask1(_i158)))) md(_i158, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
        }
      } }
      for (int _i159 = 1; _i159 <= nbox; ++_i159)
        if (((!mask1(_i159)))) mdt(_i159, imode) = mmid(imode);
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
