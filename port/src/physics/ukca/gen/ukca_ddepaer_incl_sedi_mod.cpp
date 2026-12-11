// ukca_ddepaer_incl_sedi_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_ddepaer_incl_sedi_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_setup_indices.hpp"
#include "physics/ukca/modules/ukca_ddepaer_coeff_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"
#include "physics/ukca/gen/ukca_vgrav_av_k.hpp"
#include "physics/ukca/gen/ukca_dcoff_par_av_k.hpp"

namespace lfric::physics::uk {

// ukca_ddepaer_incl_sedi (ukca_ddepaer_incl_sedi_mod.f90 lines 50-842)
void ukca_ddepaer_incl_sedi(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* rhopar_p, double* znot_p, double dtc, double* wetdp_p, double* ustr_p, double* pmid_p, double* pupper_p, double* plower_p, double* t_p, double* surtp_p, double* rhoa_p, double* mfpa_p, double* dvisc_p, double* bud_aer_mas_p, int* jlabove_p, int* ilscat_p, int sedi_on, double* sm_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::ukca_config;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_du;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_mode_setup::moment_number;
  using ukca_mode_setup::moment_mass;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_setup_indices::nmasddepsunucsol;
  using ukca_setup_indices::nmasddepsuaitsol;
  using ukca_setup_indices::nmasddepsuaccsol;
  using ukca_setup_indices::nmasddepsucorsol;
  using ukca_setup_indices::nmasddepbcaitsol;
  using ukca_setup_indices::nmasddepbcaccsol;
  using ukca_setup_indices::nmasddepbccorsol;
  using ukca_setup_indices::nmasddepbcaitins;
  using ukca_setup_indices::nmasddepocnucsol;
  using ukca_setup_indices::nmasddepocaitsol;
  using ukca_setup_indices::nmasddepocaccsol;
  using ukca_setup_indices::nmasddepoccorsol;
  using ukca_setup_indices::nmasddepocaitins;
  using ukca_setup_indices::nmasddepssaccsol;
  using ukca_setup_indices::nmasddepsscorsol;
  using ukca_setup_indices::nmasddepduaccsol;
  using ukca_setup_indices::nmasddepducorsol;
  using ukca_setup_indices::nmasddepduaccins;
  using ukca_setup_indices::nmasddepducorins;
  using ukca_setup_indices::nmasddepdusupins;
  using ukca_ddepaer_coeff_mod::alpha;
  using ukca_ddepaer_coeff_mod::cr;
  using ukca_ddepaer_coeff_mod::yr;
  using ukca_ddepaer_coeff_mod::ls_ice;
  using ukca_ddepaer_coeff_mod::ls_ocean;
  using ukca_ddepaer_coeff_mod::ls_soil;
  using ukca_ddepaer_coeff_mod::ls_water;
  using planet_constants_mod::vkman;
  const auto& gg = planet_constants_mod::g;
  const auto& rgas = planet_constants_mod::r;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V2<double> rhopar{rhopar_p, 1, (nbox), 1, (nmodes)};
  V1<double> znot{znot_p, 1};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V1<double> ustr{ustr_p, 1};
  V1<double> pmid{pmid_p, 1};
  V1<double> pupper{pupper_p, 1};
  V1<double> plower{plower_p, 1};
  V1<double> t{t_p, 1};
  V1<double> surtp{surtp_p, 1};
  V1<double> rhoa{rhoa_p, 1};
  V1<double> mfpa{mfpa_p, 1};
  V1<double> dvisc{dvisc_p, 1};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  V1<int> jlabove{jlabove_p, 1};
  V1<int> ilscat{ilscat_p, 1};
  V1<double> sm{sm_p, 1};
  const double cfl_fraction = 0.9;
  A1<double> dtsedi = mk1<double>(1, {3600.0, 3600.0, 1800.0, 900.0, 3600.0, 1800.0, 900.0, 300.0});
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_DDEPAER_INCL_SEDI";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int isedi = uninit_value<int>();
  [[maybe_unused]] int nsedi = uninit_value<int>();
  [[maybe_unused]] A1<lg> mask2(1, nbox);
  [[maybe_unused]] A1<lg> mask3(1, nbox);
  [[maybe_unused]] A1<lg> mask4(1, nbox);
  [[maybe_unused]] A1<lg> masksurf(1, nbox);
  [[maybe_unused]] A1<lg> mask_smoo(1, nbox);
  [[maybe_unused]] A1<lg> mask_vege(1, nbox);
  [[maybe_unused]] A1<lg> mask_above_lim(1, nbox);
  [[maybe_unused]] double dtmode = uninit_value<double>();
  [[maybe_unused]] A1<double> ps_av_0(1, nbox);
  [[maybe_unused]] A1<double> ps_av_3(1, nbox);
  [[maybe_unused]] A1<double> kvisc(1, nbox);
  [[maybe_unused]] A1<double> vgrav_av_0(1, nbox);
  [[maybe_unused]] A1<double> vgrav_av_3(1, nbox);
  [[maybe_unused]] A1<double> vgrav_av_0_up(1, nbox);
  [[maybe_unused]] A1<double> vgrav_av_3_up(1, nbox);
  [[maybe_unused]] A1<double> dcoef_av_0(1, nbox);
  [[maybe_unused]] A1<double> dcoef_av_3(1, nbox);
  [[maybe_unused]] A1<double> eb_av_0(1, nbox);
  [[maybe_unused]] A1<double> eb_av_3(1, nbox);
  [[maybe_unused]] A1<double> eim_av_0(1, nbox);
  [[maybe_unused]] A1<double> eim_av_3(1, nbox);
  [[maybe_unused]] A1<double> ein(1, nbox);
  [[maybe_unused]] A1<double> sn_av_0(1, nbox);
  [[maybe_unused]] A1<double> sn_av_3(1, nbox);
  [[maybe_unused]] A1<double> ar(1, nbox);
  [[maybe_unused]] A1<double> sr_av_0(1, nbox);
  [[maybe_unused]] A1<double> sr_av_3(1, nbox);
  [[maybe_unused]] A1<double> vdep_av_0(1, nbox);
  [[maybe_unused]] A1<double> vdep_av_3(1, nbox);
  [[maybe_unused]] A1<double> dzmid(1, nbox);
  [[maybe_unused]] A1<double> dz(1, nbox);
  [[maybe_unused]] A1<double> dz_up(1, nbox);
  [[maybe_unused]] A1<double> t_up(1, nbox);
  [[maybe_unused]] A1<double> plo_up(1, nbox);
  [[maybe_unused]] A1<double> pup_up(1, nbox);
  [[maybe_unused]] A1<double> sm_up(1, nbox);
  [[maybe_unused]] A1<double> rhoa_up(1, nbox);
  [[maybe_unused]] A2<double> nd0(1, nbox, 1, nmodes);
  [[maybe_unused]] A3<double> md0(1, nbox, 1, nmodes, 1, glomap_variables.ncp);
  [[maybe_unused]] A2<double> nd0_up(1, nbox, 1, nmodes);
  [[maybe_unused]] A3<double> md0_up(1, nbox, 1, nmodes, 1, glomap_variables.ncp);
  [[maybe_unused]] A1<double> ndnew(1, nbox);
  [[maybe_unused]] A1<double> termin_1(1, nbox);
  [[maybe_unused]] A1<double> termin_2(1, nbox);
  [[maybe_unused]] A1<double> termin_n(1, nbox);
  [[maybe_unused]] A1<double> termout_n(1, nbox);
  [[maybe_unused]] A2<double> termin_m(1, nbox, 1, glomap_variables.ncp);
  [[maybe_unused]] A2<double> termout_m(1, nbox, 1, glomap_variables.ncp);
  [[maybe_unused]] A1<double> delnsedi(1, nbox);
  [[maybe_unused]] A2<double> delmsedi(1, nbox, 1, glomap_variables.ncp);
  [[maybe_unused]] A1<double> delmddep(1, nbox);
  [[maybe_unused]] A1<double> vgrav_lim(1, nbox);
  [[maybe_unused]] double dry_depvel_acc_scalefactor = uninit_value<double>();
  [[maybe_unused]] A1<double> p_ratio(1, nbox);
  [[maybe_unused]] A1<double> p_ratio_out(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  sigmag = glomap_variables.sigmag.view();
  for (int _i1 = 1; _i1 <= nbox; ++_i1)
    mask2(_i1) = ((jlabove(_i1) > 0));
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    if ((mask2(_i2))) t_up(_i2) = t(jlabove(_i2));
  for (int _i3 = 1; _i3 <= nbox; ++_i3)
    if ((mask2(_i3))) plo_up(_i3) = plower(jlabove(_i3));
  for (int _i4 = 1; _i4 <= nbox; ++_i4)
    if ((mask2(_i4))) pup_up(_i4) = pupper(jlabove(_i4));
  for (int _i5 = 1; _i5 <= nbox; ++_i5)
    if ((mask2(_i5))) sm_up(_i5) = sm(jlabove(_i5));
  for (int _i6 = 1; _i6 <= nbox; ++_i6)
    if ((mask2(_i6))) rhoa_up(_i6) = rhoa(jlabove(_i6));
  for (int _i7 = 1; _i7 <= nbox; ++_i7)
    if (!(mask2(_i7))) t_up(_i7) = t(_i7);
  for (int _i8 = 1; _i8 <= nbox; ++_i8)
    if (!(mask2(_i8))) plo_up(_i8) = plower(_i8);
  for (int _i9 = 1; _i9 <= nbox; ++_i9)
    if (!(mask2(_i9))) pup_up(_i9) = pupper(_i9);
  for (int _i10 = 1; _i10 <= nbox; ++_i10)
    if (!(mask2(_i10))) sm_up(_i10) = sm(_i10);
  for (int _i11 = 1; _i11 <= nbox; ++_i11)
    if (!(mask2(_i11))) rhoa_up(_i11) = rhoa(_i11);
  for (int _i12 = 1; _i12 <= nbox; ++_i12)
    p_ratio(_i12) = (plower(_i12) / pupper(_i12));
  log_v(nbox, ptr(p_ratio), ptr(p_ratio_out));
  for (int _i13 = 1; _i13 <= nbox; ++_i13)
    dz(_i13) = (((rgas * t(_i13)) * p_ratio_out(_i13)) / gg);
  for (int _i14 = 1; _i14 <= nbox; ++_i14)
    p_ratio(_i14) = (plower(_i14) / pmid(_i14));
  log_v(nbox, ptr(p_ratio), ptr(p_ratio_out));
  for (int _i15 = 1; _i15 <= nbox; ++_i15)
    dzmid(_i15) = (((rgas * t(_i15)) * p_ratio_out(_i15)) / gg);
  for (int _i16 = 1; _i16 <= nbox; ++_i16)
    p_ratio(_i16) = (plo_up(_i16) / pup_up(_i16));
  log_v(nbox, ptr(p_ratio), ptr(p_ratio_out));
  for (int _i17 = 1; _i17 <= nbox; ++_i17)
    dz_up(_i17) = (((rgas * t_up(_i17)) * p_ratio_out(_i17)) / gg);
  for (int _i18 = 1; _i18 <= nbox; ++_i18)
    kvisc(_i18) = (dvisc(_i18) / rhoa(_i18));
  for (int _i19 = 1; _i19 <= nbox; ++_i19)
    masksurf(_i19) = ((surtp(_i19) < 2.0));
  for (int _i20 = 1; _i20 <= nbox; ++_i20)
    if ((masksurf(_i20))) ar(_i20) = (std::log((dzmid(_i20) / znot(_i20))) / ((vkman * ustr(_i20))));
  { const int _e21 = nmodes;
  for (imode = 1; imode <= _e21; ++imode) {
    if (mode(imode)) {
      dtmode = fmin2(dtsedi(imode), dtc);
      nsedi = static_cast<int>(std::ceil((dtc / dtmode)));
      dtmode = (dtc / static_cast<double>(nsedi));
      { const int _e22 = nsedi;
      for (isedi = 1; isedi <= _e22; ++isedi) {
        for (int _i23 = 1; _i23 <= nbox; ++_i23)
          nd0(_i23, imode) = nd(_i23, imode);
        for (int _i25 = 1; _i25 <= glomap_variables.ncp; ++_i25)
          for (int _i24 = 1; _i24 <= nbox; ++_i24)
            md0(_i24, imode, _i25) = md(_i24, imode, _i25);
        for (int _i26 = 1; _i26 <= nbox; ++_i26)
          if ((mask2(_i26))) nd0_up(_i26, imode) = nd0(jlabove(_i26), imode);
        for (int _i27 = 1; _i27 <= nbox; ++_i27)
          if (!(mask2(_i27))) nd0_up(_i27, imode) = 0.0;
        { const int _e28 = (*ncp);
        for (icp = 1; icp <= _e28; ++icp) {
          if (component(imode, icp)) {
            for (int _i29 = 1; _i29 <= nbox; ++_i29)
              if ((mask2(_i29))) md0_up(_i29, imode, icp) = md0(jlabove(_i29), imode, icp);
            for (int _i30 = 1; _i30 <= nbox; ++_i30)
              if (!(mask2(_i30))) md0_up(_i30, imode, icp) = md0(_i30, imode, icp);
          }
        } }
        ukca_vgrav_av_k(nbox, moment_number, &wetdp(1, imode), sigmag(imode), &dvisc(1), &mfpa(1), &rhopar(1, imode), &vgrav_av_0(1));
        ukca_vgrav_av_k(nbox, moment_mass, &wetdp(1, imode), sigmag(imode), &dvisc(1), &mfpa(1), &rhopar(1, imode), &vgrav_av_3(1));
        for (int _i31 = 1; _i31 <= nbox; ++_i31)
          if ((mask2(_i31))) vgrav_av_0_up(_i31) = vgrav_av_0(jlabove(_i31));
        for (int _i32 = 1; _i32 <= nbox; ++_i32)
          if ((mask2(_i32))) vgrav_av_3_up(_i32) = vgrav_av_3(jlabove(_i32));
        for (int _i33 = 1; _i33 <= nbox; ++_i33)
          if (!(mask2(_i33))) vgrav_av_0_up(_i33) = 0.0;
        for (int _i34 = 1; _i34 <= nbox; ++_i34)
          if (!(mask2(_i34))) vgrav_av_3_up(_i34) = 0.0;
        if ((sedi_on == 0)) {
          for (int _i35 = 1; _i35 <= nbox; ++_i35)
            vgrav_av_0(_i35) = 0.0;
          for (int _i36 = 1; _i36 <= nbox; ++_i36)
            vgrav_av_3(_i36) = 0.0;
          for (int _i37 = 1; _i37 <= nbox; ++_i37)
            vgrav_av_0_up(_i37) = 0.0;
          for (int _i38 = 1; _i38 <= nbox; ++_i38)
            vgrav_av_3_up(_i38) = 0.0;
        }
        ukca_dcoff_par_av_k(nbox, moment_number, &wetdp(1, imode), sigmag(imode), &t(1), &dvisc(1), &mfpa(1), &dcoef_av_0(1));
        ukca_dcoff_par_av_k(nbox, moment_mass, &wetdp(1, imode), sigmag(imode), &t(1), &dvisc(1), &mfpa(1), &dcoef_av_3(1));
        for (int _i39 = 1; _i39 <= nbox; ++_i39)
          if ((masksurf(_i39))) ps_av_0(_i39) = (kvisc(_i39) / dcoef_av_0(_i39));
        for (int _i40 = 1; _i40 <= nbox; ++_i40)
          if ((masksurf(_i40))) ps_av_3(_i40) = (kvisc(_i40) / dcoef_av_3(_i40));
        for (int _i41 = 1; _i41 <= nbox; ++_i41)
          if ((masksurf(_i41))) eb_av_0(_i41) = frpow(ps_av_0(_i41), ((-yr(ilscat(_i41)))));
        for (int _i42 = 1; _i42 <= nbox; ++_i42)
          if ((masksurf(_i42))) eb_av_3(_i42) = frpow(ps_av_3(_i42), ((-yr(ilscat(_i42)))));
        for (int _i43 = 1; _i43 <= nbox; ++_i43)
          mask_smoo(_i43) = ((((((ilscat(_i43) == ls_ice)) || ((ilscat(_i43) == ls_ocean))) || ((ilscat(_i43) == ls_soil))) || ((ilscat(_i43) == ls_water))));
        for (int _i44 = 1; _i44 <= nbox; ++_i44)
          mask_vege(_i44) = (!mask_smoo(_i44));
        for (int _i45 = 1; _i45 <= nbox; ++_i45)
          if (((mask_smoo(_i45) && masksurf(_i45)))) sn_av_0(_i45) = (((vgrav_av_0(_i45) * ustr(_i45)) * ustr(_i45)) / dvisc(_i45));
        for (int _i46 = 1; _i46 <= nbox; ++_i46)
          if (((mask_smoo(_i46) && masksurf(_i46)))) sn_av_3(_i46) = (((vgrav_av_3(_i46) * ustr(_i46)) * ustr(_i46)) / dvisc(_i46));
        for (int _i47 = 1; _i47 <= nbox; ++_i47)
          if (((mask_vege(_i47) && masksurf(_i47)))) sn_av_0(_i47) = ((vgrav_av_0(_i47) * ustr(_i47)) / ((gg * cr(ilscat(_i47)))));
        for (int _i48 = 1; _i48 <= nbox; ++_i48)
          if (((mask_vege(_i48) && masksurf(_i48)))) sn_av_3(_i48) = ((vgrav_av_3(_i48) * ustr(_i48)) / ((gg * cr(ilscat(_i48)))));
        for (int _i49 = 1; _i49 <= nbox; ++_i49)
          if ((masksurf(_i49))) eim_av_0(_i49) = fipow(((sn_av_0(_i49) / ((alpha(ilscat(_i49)) + sn_av_0(_i49))))), 2);
        for (int _i50 = 1; _i50 <= nbox; ++_i50)
          if ((masksurf(_i50))) eim_av_3(_i50) = fipow(((sn_av_3(_i50) / ((alpha(ilscat(_i50)) + sn_av_3(_i50))))), 2);
        for (int _i51 = 1; _i51 <= nbox; ++_i51)
          if (((mask_smoo(_i51) && masksurf(_i51)))) ein(_i51) = 0.0;
        for (int _i52 = 1; _i52 <= nbox; ++_i52)
          if (((mask_vege(_i52) && masksurf(_i52)))) ein(_i52) = (0.5 * ((((wetdp(_i52, imode) * wetdp(_i52, imode)) / cr(ilscat(_i52))) / cr(ilscat(_i52)))));
        if (((((imode == 3) || (imode == 6))) && ukca_config.l_ukca_scale_ppe)) {
          dry_depvel_acc_scalefactor = glomap_config.dry_depvel_acc_scaling;
        } else {
          dry_depvel_acc_scalefactor = 1.0;
        }
        for (int _i53 = 1; _i53 <= nbox; ++_i53)
          if ((masksurf(_i53))) sr_av_0(_i53) = (1.0 / (((3.0 * ustr(_i53)) * (((eb_av_0(_i53) + eim_av_0(_i53)) + ein(_i53))))));
        for (int _i54 = 1; _i54 <= nbox; ++_i54)
          if ((masksurf(_i54))) sr_av_3(_i54) = (1.0 / (((3.0 * ustr(_i54)) * (((eb_av_3(_i54) + eim_av_3(_i54)) + ein(_i54))))));
        for (int _i55 = 1; _i55 <= nbox; ++_i55)
          if ((masksurf(_i55))) vdep_av_0(_i55) = (vgrav_av_0(_i55) + (dry_depvel_acc_scalefactor / ((ar(_i55) + sr_av_0(_i55)))));
        for (int _i56 = 1; _i56 <= nbox; ++_i56)
          if ((masksurf(_i56))) vdep_av_3(_i56) = (vgrav_av_3(_i56) + (dry_depvel_acc_scalefactor / ((ar(_i56) + sr_av_3(_i56)))));
        for (int _i57 = 1; _i57 <= nbox; ++_i57)
          if ((masksurf(_i57))) vgrav_av_0(_i57) = vdep_av_0(_i57);
        for (int _i58 = 1; _i58 <= nbox; ++_i58)
          if ((masksurf(_i58))) vgrav_av_3(_i58) = vdep_av_3(_i58);
        for (int _i59 = 1; _i59 <= nbox; ++_i59)
          vgrav_lim(_i59) = ((cfl_fraction * dz(_i59)) / dtmode);
        for (int _i60 = 1; _i60 <= nbox; ++_i60)
          mask_above_lim(_i60) = ((vgrav_av_0(_i60) > vgrav_lim(_i60)));
        for (int _i61 = 1; _i61 <= nbox; ++_i61)
          if ((mask_above_lim(_i61))) vgrav_av_0(_i61) = vgrav_lim(_i61);
        for (int _i62 = 1; _i62 <= nbox; ++_i62)
          mask_above_lim(_i62) = ((vgrav_av_3(_i62) > vgrav_lim(_i62)));
        for (int _i63 = 1; _i63 <= nbox; ++_i63)
          if ((mask_above_lim(_i63))) vgrav_av_3(_i63) = vgrav_lim(_i63);
        for (int _i64 = 1; _i64 <= nbox; ++_i64)
          vgrav_lim(_i64) = ((cfl_fraction * dz_up(_i64)) / dtmode);
        for (int _i65 = 1; _i65 <= nbox; ++_i65)
          mask_above_lim(_i65) = ((vgrav_av_0_up(_i65) > vgrav_lim(_i65)));
        for (int _i66 = 1; _i66 <= nbox; ++_i66)
          if ((mask_above_lim(_i66))) vgrav_av_0_up(_i66) = vgrav_lim(_i66);
        for (int _i67 = 1; _i67 <= nbox; ++_i67)
          mask_above_lim(_i67) = ((vgrav_av_3_up(_i67) > vgrav_lim(_i67)));
        for (int _i68 = 1; _i68 <= nbox; ++_i68)
          if ((mask_above_lim(_i68))) vgrav_av_3_up(_i68) = vgrav_lim(_i68);
        for (int _i69 = 1; _i69 <= nbox; ++_i69)
          if ((mask2(_i69))) termin_1(_i69) = (nd0_up(_i69, imode) / dz_up(_i69));
        for (int _i70 = 1; _i70 <= nbox; ++_i70)
          if ((mask2(_i70))) termin_2(_i70) = (((sm_up(_i70) * rhoa(_i70)) / sm(_i70)) / rhoa_up(_i70));
        for (int _i71 = 1; _i71 <= nbox; ++_i71)
          if ((mask2(_i71))) termin_n(_i71) = (((termin_1(_i71) * termin_2(_i71)) * dtmode) * vgrav_av_0_up(_i71));
        for (int _i72 = 1; _i72 <= nbox; ++_i72)
          if (!(mask2(_i72))) termin_n(_i72) = 0.0;
        { const int _e73 = (*ncp);
        for (icp = 1; icp <= _e73; ++icp) {
          if (component(imode, icp)) {
            for (int _i74 = 1; _i74 <= nbox; ++_i74)
              if ((mask2(_i74))) termin_1(_i74) = ((nd0_up(_i74, imode) * md0_up(_i74, imode, icp)) / dz_up(_i74));
            for (int _i75 = 1; _i75 <= nbox; ++_i75)
              if ((mask2(_i75))) termin_m(_i75, icp) = (((termin_1(_i75) * termin_2(_i75)) * dtmode) * vgrav_av_3_up(_i75));
            for (int _i76 = 1; _i76 <= nbox; ++_i76)
              if (!(mask2(_i76))) termin_m(_i76, icp) = 0.0;
          }
        } }
        for (int _i77 = 1; _i77 <= nbox; ++_i77)
          termout_n(_i77) = ((((nd0(_i77, imode) / dz(_i77))) * dtmode) * vgrav_av_0(_i77));
        { const int _e78 = (*ncp);
        for (icp = 1; icp <= _e78; ++icp) {
          if (component(imode, icp)) {
            for (int _i79 = 1; _i79 <= nbox; ++_i79)
              termout_m(_i79, icp) = (((((nd0(_i79, imode) * md0(_i79, imode, icp)) / dz(_i79))) * dtmode) * vgrav_av_3(_i79));
          }
        } }
        for (int _i80 = 1; _i80 <= nbox; ++_i80)
          delnsedi(_i80) = (-((termin_n(_i80) - termout_n(_i80))));
        { const int _e81 = (*ncp);
        for (icp = 1; icp <= _e81; ++icp) {
          if (component(imode, icp)) {
            for (int _i82 = 1; _i82 <= nbox; ++_i82)
              delmsedi(_i82, icp) = (-((termin_m(_i82, icp) - termout_m(_i82, icp))));
          }
        } }
        for (int _i83 = 1; _i83 <= nbox; ++_i83)
          mask3(_i83) = ((((nd0(_i83, imode) > num_eps(imode))) || ((nd0_up(_i83, imode) > num_eps(imode)))));
        for (int _i84 = 1; _i84 <= nbox; ++_i84)
          mask4(_i84) = (mask3(_i84) && masksurf(_i84));
        for (int _i85 = 1; _i85 <= nbox; ++_i85)
          if ((mask3(_i85))) ndnew(_i85) = (nd0(_i85, imode) - delnsedi(_i85));
        for (int _i86 = 1; _i86 <= nbox; ++_i86)
          if ((mask3(_i86))) mdt(_i86, imode) = 0.0;
        { const int _e87 = (*ncp);
        for (icp = 1; icp <= _e87; ++icp) {
          if (component(imode, icp)) {
            for (int _i88 = 1; _i88 <= nbox; ++_i88)
              if ((mask3(_i88))) md(_i88, imode, icp) = ((((md0(_i88, imode, icp) * nd0(_i88, imode)) - delmsedi(_i88, icp))) / ndnew(_i88));
            for (int _i89 = 1; _i89 <= nbox; ++_i89)
              if ((mask3(_i89))) mdt(_i89, imode) = (mdt(_i89, imode) + md(_i89, imode, icp));
          }
        } }
        for (int _i90 = 1; _i90 <= nbox; ++_i90)
          if ((mask3(_i90))) nd(_i90, imode) = ndnew(_i90);
        { const int _e91 = (*ncp);
        for (icp = 1; icp <= _e91; ++icp) {
          if (component(imode, icp)) {
            for (int _i92 = 1; _i92 <= nbox; ++_i92)
              if ((mask4(_i92))) delmddep(_i92) = termout_m(_i92, icp);
            if ((icp == cp_su)) {
              if ((((imode == mode_nuc_sol)) && ((nmasddepsunucsol > 0)))) {
                for (int _i93 = 1; _i93 <= nbox; ++_i93)
                  if ((mask4(_i93))) bud_aer_mas(_i93, nmasddepsunucsol) = (bud_aer_mas(_i93, nmasddepsunucsol) + delmddep(_i93));
              }
              if ((((imode == mode_ait_sol)) && ((nmasddepsuaitsol > 0)))) {
                for (int _i94 = 1; _i94 <= nbox; ++_i94)
                  if ((mask4(_i94))) bud_aer_mas(_i94, nmasddepsuaitsol) = (bud_aer_mas(_i94, nmasddepsuaitsol) + delmddep(_i94));
              }
              if ((((imode == mode_acc_sol)) && ((nmasddepsuaccsol > 0)))) {
                for (int _i95 = 1; _i95 <= nbox; ++_i95)
                  if ((mask4(_i95))) bud_aer_mas(_i95, nmasddepsuaccsol) = (bud_aer_mas(_i95, nmasddepsuaccsol) + delmddep(_i95));
              }
              if ((((imode == mode_cor_sol)) && ((nmasddepsucorsol > 0)))) {
                for (int _i96 = 1; _i96 <= nbox; ++_i96)
                  if ((mask4(_i96))) bud_aer_mas(_i96, nmasddepsucorsol) = (bud_aer_mas(_i96, nmasddepsucorsol) + delmddep(_i96));
              }
            }
            if ((icp == cp_bc)) {
              if ((((imode == mode_ait_sol)) && ((nmasddepbcaitsol > 0)))) {
                for (int _i97 = 1; _i97 <= nbox; ++_i97)
                  if ((mask4(_i97))) bud_aer_mas(_i97, nmasddepbcaitsol) = (bud_aer_mas(_i97, nmasddepbcaitsol) + delmddep(_i97));
              }
              if ((((imode == mode_acc_sol)) && ((nmasddepbcaccsol > 0)))) {
                for (int _i98 = 1; _i98 <= nbox; ++_i98)
                  if ((mask4(_i98))) bud_aer_mas(_i98, nmasddepbcaccsol) = (bud_aer_mas(_i98, nmasddepbcaccsol) + delmddep(_i98));
              }
              if ((((imode == mode_cor_sol)) && ((nmasddepbccorsol > 0)))) {
                for (int _i99 = 1; _i99 <= nbox; ++_i99)
                  if ((mask4(_i99))) bud_aer_mas(_i99, nmasddepbccorsol) = (bud_aer_mas(_i99, nmasddepbccorsol) + delmddep(_i99));
              }
              if ((((imode == mode_ait_insol)) && ((nmasddepbcaitins > 0)))) {
                for (int _i100 = 1; _i100 <= nbox; ++_i100)
                  if ((mask4(_i100))) bud_aer_mas(_i100, nmasddepbcaitins) = (bud_aer_mas(_i100, nmasddepbcaitins) + delmddep(_i100));
              }
            }
            if ((icp == cp_oc)) {
              if ((((imode == mode_nuc_sol)) && ((nmasddepocnucsol > 0)))) {
                for (int _i101 = 1; _i101 <= nbox; ++_i101)
                  if ((mask4(_i101))) bud_aer_mas(_i101, nmasddepocnucsol) = (bud_aer_mas(_i101, nmasddepocnucsol) + delmddep(_i101));
              }
              if ((((imode == mode_ait_sol)) && ((nmasddepocaitsol > 0)))) {
                for (int _i102 = 1; _i102 <= nbox; ++_i102)
                  if ((mask4(_i102))) bud_aer_mas(_i102, nmasddepocaitsol) = (bud_aer_mas(_i102, nmasddepocaitsol) + delmddep(_i102));
              }
              if ((((imode == mode_acc_sol)) && ((nmasddepocaccsol > 0)))) {
                for (int _i103 = 1; _i103 <= nbox; ++_i103)
                  if ((mask4(_i103))) bud_aer_mas(_i103, nmasddepocaccsol) = (bud_aer_mas(_i103, nmasddepocaccsol) + delmddep(_i103));
              }
              if ((((imode == mode_cor_sol)) && ((nmasddepoccorsol > 0)))) {
                for (int _i104 = 1; _i104 <= nbox; ++_i104)
                  if ((mask4(_i104))) bud_aer_mas(_i104, nmasddepoccorsol) = (bud_aer_mas(_i104, nmasddepoccorsol) + delmddep(_i104));
              }
              if ((((imode == mode_ait_insol)) && ((nmasddepocaitins > 0)))) {
                for (int _i105 = 1; _i105 <= nbox; ++_i105)
                  if ((mask4(_i105))) bud_aer_mas(_i105, nmasddepocaitins) = (bud_aer_mas(_i105, nmasddepocaitins) + delmddep(_i105));
              }
            }
            if ((icp == cp_cl)) {
              if ((((imode == mode_acc_sol)) && ((nmasddepssaccsol > 0)))) {
                for (int _i106 = 1; _i106 <= nbox; ++_i106)
                  if ((mask4(_i106))) bud_aer_mas(_i106, nmasddepssaccsol) = (bud_aer_mas(_i106, nmasddepssaccsol) + delmddep(_i106));
              }
              if ((((imode == mode_cor_sol)) && ((nmasddepsscorsol > 0)))) {
                for (int _i107 = 1; _i107 <= nbox; ++_i107)
                  if ((mask4(_i107))) bud_aer_mas(_i107, nmasddepsscorsol) = (bud_aer_mas(_i107, nmasddepsscorsol) + delmddep(_i107));
              }
            }
            if ((icp == cp_so)) {
              throw std::runtime_error("ukca_ddepaer_incl_sedi: lines 745-756 not ported (not run in the BOMEX reference)");
            }
            if ((icp == cp_du)) {
              if ((((imode == mode_acc_sol)) && ((nmasddepduaccsol > 0)))) {
                for (int _i108 = 1; _i108 <= nbox; ++_i108)
                  if ((mask4(_i108))) bud_aer_mas(_i108, nmasddepduaccsol) = (bud_aer_mas(_i108, nmasddepduaccsol) + delmddep(_i108));
              }
              if ((((imode == mode_cor_sol)) && ((nmasddepducorsol > 0)))) {
                for (int _i109 = 1; _i109 <= nbox; ++_i109)
                  if ((mask4(_i109))) bud_aer_mas(_i109, nmasddepducorsol) = (bud_aer_mas(_i109, nmasddepducorsol) + delmddep(_i109));
              }
              if ((((imode == mode_acc_insol)) && ((nmasddepduaccins > 0)))) {
                for (int _i110 = 1; _i110 <= nbox; ++_i110)
                  if ((mask4(_i110))) bud_aer_mas(_i110, nmasddepduaccins) = (bud_aer_mas(_i110, nmasddepduaccins) + delmddep(_i110));
              }
              if ((((imode == mode_cor_insol)) && ((nmasddepducorins > 0)))) {
                for (int _i111 = 1; _i111 <= nbox; ++_i111)
                  if ((mask4(_i111))) bud_aer_mas(_i111, nmasddepducorins) = (bud_aer_mas(_i111, nmasddepducorins) + delmddep(_i111));
              }
              if ((((imode == mode_sup_insol)) && ((nmasddepdusupins > 0)))) {
                for (int _i112 = 1; _i112 <= nbox; ++_i112)
                  if ((mask4(_i112))) bud_aer_mas(_i112, nmasddepdusupins) = (bud_aer_mas(_i112, nmasddepdusupins) + delmddep(_i112));
              }
            }
            if ((icp == cp_no3)) {
              throw std::runtime_error("ukca_ddepaer_incl_sedi: lines 779-787 not ported (not run in the BOMEX reference)");
            }
            if ((icp == cp_nh4)) {
              throw std::runtime_error("ukca_ddepaer_incl_sedi: lines 793-801 not ported (not run in the BOMEX reference)");
            }
            if ((icp == cp_nn)) {
              throw std::runtime_error("ukca_ddepaer_incl_sedi: lines 804-809 not ported (not run in the BOMEX reference)");
            }
            if ((icp == cp_mp)) {
              throw std::runtime_error("ukca_ddepaer_incl_sedi: lines 812-832 not ported (not run in the BOMEX reference)");
            }
          }
        } }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
