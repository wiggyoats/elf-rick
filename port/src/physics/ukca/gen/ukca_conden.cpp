// ukca_conden (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_conden.hpp"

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
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"
#include "physics/ukca/gen/ukca_cond_coff_v.hpp"

namespace lfric::physics::uk {

// ukca_conden (ukca_conden.f90 lines 49-802)
void ukca_conden(int nbox, int nchemg, int nbudaer, int ifuchs, int idcmfp, int icondiam, double* nd_p, double* tsqrt_p, double* rhoa_p, double* airdm3_p, double dtz, double* wetdp_p, double* pmid_p, double* t_p, double* md_p, double* mdt_p, double* gc_p, double* bud_aer_mas_p, double* delgc_cond_p, double* ageterm1_p, double* s_cond_s_p) {
  using ukca_constants::conc_eps;
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nmodes_ins;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_setup_indices::mh2so4;
  using ukca_setup_indices::msec_org;
  using ukca_setup_indices::msec_orgi;
  using ukca_setup_indices::nmascondocaccins;
  using ukca_setup_indices::nmascondocaccsol;
  using ukca_setup_indices::nmascondocaitins;
  using ukca_setup_indices::nmascondocaitsol;
  using ukca_setup_indices::nmascondoccorins;
  using ukca_setup_indices::nmascondoccorsol;
  using ukca_setup_indices::nmascondocnucsol;
  using ukca_setup_indices::nmascondsoaccins;
  using ukca_setup_indices::nmascondsoaccsol;
  using ukca_setup_indices::nmascondsoaitins;
  using ukca_setup_indices::nmascondsoaitsol;
  using ukca_setup_indices::nmascondsocorins;
  using ukca_setup_indices::nmascondsocorsol;
  using ukca_setup_indices::nmascondsonucsol;
  using ukca_setup_indices::nmascondsuaccins;
  using ukca_setup_indices::nmascondsuaccsol;
  using ukca_setup_indices::nmascondsuaitins;
  using ukca_setup_indices::nmascondsuaitsol;
  using ukca_setup_indices::nmascondsucorins;
  using ukca_setup_indices::nmascondsucorsol;
  using ukca_setup_indices::nmascondsunucsol;
  using ukca_setup_indices::nmascondsusupins;
  using ukca_setup_indices::nmascondocsupins;
  using ukca_setup_indices::nmascondsosupins;
  using ukca_setup_indices::dimen;
  using ukca_setup_indices::condensable;
  using ukca_setup_indices::condensable_choice;
  using ukca_setup_indices::mm_gas;
  using umprintmgr::ummessage;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V1<double> tsqrt{tsqrt_p, 1};
  V1<double> rhoa{rhoa_p, 1};
  V1<double> airdm3{airdm3_p, 1};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V1<double> pmid{pmid_p, 1};
  V1<double> t{t_p, 1};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V2<double> gc{gc_p, 1, (nbox), 1, (nchemg)};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  V2<double> delgc_cond{delgc_cond_p, 1, (nbox), 1, (nchemg)};
  V3<double> ageterm1{ageterm1_p, 1, (nbox), 1, (nmodes_ins), 1, (nchemg)};
  V1<double> s_cond_s{s_cond_s_p, 1};
  const double se_sol = 1.0;
  const double se_ins = 1.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CONDEN";
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int jv = uninit_value<int>();
  [[maybe_unused]] int ierr = uninit_value<int>();
  [[maybe_unused]] A1<lg> mask1(1, nbox);
  [[maybe_unused]] A1<lg> mask2(1, nbox);
  [[maybe_unused]] A1<lg> mask3(1, nbox);
  [[maybe_unused]] A1<lg> mask3i(1, nbox);
  [[maybe_unused]] A1<lg> mask4i(1, nbox);
  [[maybe_unused]] double dmol = uninit_value<double>();
  [[maybe_unused]] double mmcg = uninit_value<double>();
  [[maybe_unused]] A1<double> cc(1, nbox);
  [[maybe_unused]] A1<double> rp(1, nbox);
  [[maybe_unused]] A1<double> sumnc(1, nbox);
  [[maybe_unused]] A2<double> nc(1, nbox, 1, nmodes);
  [[maybe_unused]] A1<double> deltams(1, nbox);
  [[maybe_unused]] A1<double> deltami(1, nbox);
  [[maybe_unused]] double se = uninit_value<double>();
  [[maybe_unused]] double y2 = uninit_value<double>();
  [[maybe_unused]] double aa = uninit_value<double>();
  [[maybe_unused]] A1<double> aa_modes(1, nmodes);
  [[maybe_unused]] A1<double> sinkarr(1, nbox);
  [[maybe_unused]] double difvol = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mode = glomap_variables.mode.view();
  modesol = glomap_variables.modesol.view();
  num_eps = glomap_variables.num_eps.view();
  sigmag = glomap_variables.sigmag.view();
  topmode = &glomap_variables.topmode;
  for (int _i3 = 1; _i3 <= nchemg; ++_i3)
    for (int _i2 = 1; _i2 <= nmodes_ins; ++_i2)
      for (int _i1 = 1; _i1 <= nbox; ++_i1)
        ageterm1(_i1, _i2, _i3) = 0.0;
  for (int _i4 = 1; _i4 <= nbox; ++_i4)
    s_cond_s(_i4) = 0.0;
  for (int _i5 = 1; _i5 <= nbox; ++_i5)
    sinkarr(_i5) = 0.0;
  { const auto _c6 = icondiam;
  if (_c6 == 1) {
    for (int _i7 = 1; _i7 <= nmodes; ++_i7)
      aa_modes(_i7) = 0.0;
  }
  else if (_c6 == 2) {
    aa_modes(1) = 2.0;
    aa_modes(2) = 1.9;
    aa_modes(3) = 1.5;
    aa_modes(4) = 1.1;
    aa_modes(5) = 1.9;
    aa_modes(6) = 1.5;
    aa_modes(7) = 1.1;
    aa_modes(8) = 1.1;
  }
  else {
    ierr = 1;
    umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string("ukca_conden")), nullptr, nullptr, nullptr, nullptr);
    throw std::runtime_error("ukca_conden: error exit (ereport)");
  }
  }
  { const int _e8 = nchemg;
  for (jv = 1; jv <= _e8; ++jv) {
    if (condensable(jv)) {
      icp = condensable_choice(jv);
      dmol = dimen(jv);
      mmcg = mm_gas(jv);
      for (int _i9 = 1; _i9 <= nbox; ++_i9)
        delgc_cond(_i9, jv) = 0.0;
      for (int _i10 = 1; _i10 <= nbox; ++_i10)
        mask1(_i10) = (gc(_i10, jv) > conc_eps);
      for (int _i11 = 1; _i11 <= nbox; ++_i11)
        sumnc(_i11) = 0.0;
      { const int _e12 = (*topmode);
      for (imode = 1; imode <= _e12; ++imode) {
        if (mode(imode)) {
          aa = aa_modes(imode);
          y2 = std::exp(((((0.5 * aa) * aa) * std::log(sigmag(imode))) * std::log(sigmag(imode))));
          for (int _i13 = 1; _i13 <= nbox; ++_i13)
            nc(_i13, imode) = 0.0;
          for (int _i14 = 1; _i14 <= nbox; ++_i14)
            mask2(_i14) = (mask1(_i14) && ((nd(_i14, imode) > num_eps(imode))));
          for (int _i15 = 1; _i15 <= nbox; ++_i15)
            rp(_i15) = ((wetdp(_i15, imode) * 0.5) * y2);
          { const auto _c16 = modesol(imode);
          if (_c16 == 1) {
            se = se_sol;
          }
          else if (_c16 == 0) {
            se = se_ins;
          }
          }
          if ((jv == mh2so4)) {
            difvol = 51.96;
          } else if (((jv == msec_org) || (jv == msec_orgi))) {
            difvol = 204.14;
          } else {
            throw std::runtime_error("ukca_conden: lines 340-341 not ported (not run in the BOMEX reference)");
          }
          ukca_cond_coff_v(nbox, ptr(mask2), ptr(rp), ptr(tsqrt), ptr(airdm3), ptr(rhoa), mmcg, se, dmol, ifuchs, ptr(cc), ptr(sinkarr), ptr(pmid), ptr(t), difvol, idcmfp);
          for (int _i17 = 1; _i17 <= nbox; ++_i17)
            if ((mask2(_i17))) nc(_i17, imode) = (nd(_i17, imode) * cc(_i17));
          for (int _i18 = 1; _i18 <= nbox; ++_i18)
            if ((mask2(_i18))) sumnc(_i18) = (sumnc(_i18) + nc(_i18, imode));
          if ((jv == mh2so4)) {
            for (int _i19 = 1; _i19 <= nbox; ++_i19)
              s_cond_s(_i19) = (s_cond_s(_i19) + (nd(_i19, imode) * sinkarr(_i19)));
          }
        }
      } }
      for (int _i20 = 1; _i20 <= nbox; ++_i20)
        if ((mask1(_i20))) delgc_cond(_i20, jv) = (gc(_i20, jv) * ((1.0 - std::exp((-(sumnc(_i20) * dtz))))));
      for (int _i21 = 1; _i21 <= nbox; ++_i21)
        mask2(_i21) = (mask1(_i21) && ((delgc_cond(_i21, jv) > conc_eps)));
      std::vector<char> _mask22(std::size_t(((nbox) - (1) + 1)));
      for (int _i23 = 1; _i23 <= nbox; ++_i23)
        _mask22[std::size_t((_i23 - (1)))] = ((mask2(_i23) && (delgc_cond(_i23, jv) > gc(_i23, jv))));
      for (int _i24 = 1; _i24 <= nbox; ++_i24)
        if (_mask22[std::size_t((_i24 - (1)))]) delgc_cond(_i24, jv) = (delgc_cond(_i24, jv) / gc(_i24, jv));
      for (int _i25 = 1; _i25 <= nbox; ++_i25)
        if ((mask2(_i25))) gc(_i25, jv) = (gc(_i25, jv) - delgc_cond(_i25, jv));
      { const int _e26 = mode_cor_sol;
      for (imode = mode_nuc_sol; imode <= _e26; ++imode) {
        if (mode(imode)) {
          for (int _i27 = 1; _i27 <= nbox; ++_i27)
            deltams(_i27) = 0.0;
          for (int _i28 = 1; _i28 <= nbox; ++_i28)
            deltami(_i28) = 0.0;
          for (int _i29 = 1; _i29 <= nbox; ++_i29)
            mask3(_i29) = (mask2(_i29) && ((nd(_i29, imode) > num_eps(imode))));
          for (int _i30 = 1; _i30 <= nbox; ++_i30)
            mask3i(_i30) = false;
          for (int _i31 = 1; _i31 <= nbox; ++_i31)
            mask4i(_i31) = false;
          if ((mode(mode_ait_insol) && ((imode == mode_ait_sol)))) {
            for (int _i32 = 1; _i32 <= nbox; ++_i32)
              mask3i(_i32) = (mask2(_i32) && ((nd(_i32, mode_ait_insol) > num_eps(imode))));
          }
          if (((mode(mode_acc_insol) && ((imode == mode_acc_sol))) && (((*topmode) > mode_ait_insol)))) {
            for (int _i33 = 1; _i33 <= nbox; ++_i33)
              mask3i(_i33) = (mask2(_i33) && ((nd(_i33, mode_acc_insol) > num_eps(imode))));
          }
          if (((mode(mode_cor_insol) && ((imode == mode_cor_sol))) && (((*topmode) > mode_ait_insol)))) {
            for (int _i34 = 1; _i34 <= nbox; ++_i34)
              mask3i(_i34) = (mask2(_i34) && ((nd(_i34, mode_cor_insol) > num_eps(imode))));
          }
          if (((mode(mode_sup_insol) && ((imode == mode_cor_sol))) && (((*topmode) > mode_ait_insol)))) {
            for (int _i35 = 1; _i35 <= nbox; ++_i35)
              mask4i(_i35) = (mask2(_i35) && ((nd(_i35, mode_sup_insol) > num_eps(imode))));
          }
          if ((imode == mode_nuc_sol)) {
            if ((((icp == cp_su)) && ((nmascondsunucsol > 0)))) {
              for (int _i36 = 1; _i36 <= nbox; ++_i36)
                if ((mask3(_i36))) deltams(_i36) = ((delgc_cond(_i36, jv) * nc(_i36, imode)) / sumnc(_i36));
              for (int _i37 = 1; _i37 <= nbox; ++_i37)
                if ((mask3(_i37))) bud_aer_mas(_i37, nmascondsunucsol) = (bud_aer_mas(_i37, nmascondsunucsol) + deltams(_i37));
            }
            if (((msec_orgi > 0) && (jv == msec_orgi))) {
              throw std::runtime_error("ukca_conden: lines 415-422 not ported (not run in the BOMEX reference)");
            } else {
              if ((((icp == cp_oc)) && ((nmascondocnucsol > 0)))) {
                for (int _i38 = 1; _i38 <= nbox; ++_i38)
                  if ((mask3(_i38))) deltams(_i38) = ((delgc_cond(_i38, jv) * nc(_i38, imode)) / sumnc(_i38));
                for (int _i39 = 1; _i39 <= nbox; ++_i39)
                  if ((mask3(_i39))) bud_aer_mas(_i39, nmascondocnucsol) = (bud_aer_mas(_i39, nmascondocnucsol) + deltams(_i39));
              }
            }
            if ((((icp == cp_so)) && ((nmascondsonucsol > 0)))) {
              for (int _i40 = 1; _i40 <= nbox; ++_i40)
                if ((mask3(_i40))) deltams(_i40) = ((delgc_cond(_i40, jv) * nc(_i40, imode)) / sumnc(_i40));
              for (int _i41 = 1; _i41 <= nbox; ++_i41)
                if ((mask3(_i41))) bud_aer_mas(_i41, nmascondsonucsol) = (bud_aer_mas(_i41, nmascondsonucsol) + deltams(_i41));
            }
          }
          if ((imode == mode_ait_sol)) {
            if ((((icp == cp_su)) && ((nmascondsuaitsol > 0)))) {
              for (int _i42 = 1; _i42 <= nbox; ++_i42)
                if ((mask3(_i42))) deltams(_i42) = ((delgc_cond(_i42, jv) * nc(_i42, imode)) / sumnc(_i42));
              for (int _i43 = 1; _i43 <= nbox; ++_i43)
                if ((mask3(_i43))) bud_aer_mas(_i43, nmascondsuaitsol) = (bud_aer_mas(_i43, nmascondsuaitsol) + deltams(_i43));
            }
            if ((((icp == cp_su)) && ((nmascondsuaitins > 0)))) {
              for (int _i44 = 1; _i44 <= nbox; ++_i44)
                if ((mask3i(_i44))) deltami(_i44) = ((delgc_cond(_i44, jv) * nc(_i44, mode_ait_insol)) / sumnc(_i44));
              for (int _i45 = 1; _i45 <= nbox; ++_i45)
                if ((mask3i(_i45))) bud_aer_mas(_i45, nmascondsuaitins) = (bud_aer_mas(_i45, nmascondsuaitins) + deltami(_i45));
              for (int _i46 = 1; _i46 <= nbox; ++_i46)
                if ((mask3i(_i46))) ageterm1(_i46, mode_nuc_sol, jv) = deltami(_i46);
            }
            if (((msec_orgi > 0) && (jv == msec_orgi))) {
              throw std::runtime_error("ukca_conden: lines 474-481 not ported (not run in the BOMEX reference)");
            } else {
              if ((((icp == cp_oc)) && ((nmascondocaitsol > 0)))) {
                for (int _i47 = 1; _i47 <= nbox; ++_i47)
                  if ((mask3(_i47))) deltams(_i47) = ((delgc_cond(_i47, jv) * nc(_i47, imode)) / sumnc(_i47));
                for (int _i48 = 1; _i48 <= nbox; ++_i48)
                  if ((mask3(_i48))) bud_aer_mas(_i48, nmascondocaitsol) = (bud_aer_mas(_i48, nmascondocaitsol) + deltams(_i48));
              }
            }
            if (((msec_orgi > 0) && (jv == msec_orgi))) {
              throw std::runtime_error("ukca_conden: lines 494-502 not ported (not run in the BOMEX reference)");
            } else {
              if ((((icp == cp_oc)) && ((nmascondocaitins > 0)))) {
                for (int _i49 = 1; _i49 <= nbox; ++_i49)
                  if ((mask3i(_i49))) deltami(_i49) = ((delgc_cond(_i49, jv) * nc(_i49, mode_ait_insol)) / sumnc(_i49));
                for (int _i50 = 1; _i50 <= nbox; ++_i50)
                  if ((mask3i(_i50))) bud_aer_mas(_i50, nmascondocaitins) = (bud_aer_mas(_i50, nmascondocaitins) + deltami(_i50));
                for (int _i51 = 1; _i51 <= nbox; ++_i51)
                  if ((mask3i(_i51))) ageterm1(_i51, mode_nuc_sol, jv) = deltami(_i51);
              }
            }
            if ((((icp == cp_so)) && ((nmascondsoaitsol > 0)))) {
              for (int _i52 = 1; _i52 <= nbox; ++_i52)
                if ((mask3(_i52))) deltams(_i52) = ((delgc_cond(_i52, jv) * nc(_i52, imode)) / sumnc(_i52));
              for (int _i53 = 1; _i53 <= nbox; ++_i53)
                if ((mask3(_i53))) bud_aer_mas(_i53, nmascondsoaitsol) = (bud_aer_mas(_i53, nmascondsoaitsol) + deltams(_i53));
            }
            if ((((icp == cp_so)) && ((nmascondsoaitins > 0)))) {
              for (int _i54 = 1; _i54 <= nbox; ++_i54)
                if ((mask3i(_i54))) deltami(_i54) = ((delgc_cond(_i54, jv) * nc(_i54, mode_ait_insol)) / sumnc(_i54));
              for (int _i55 = 1; _i55 <= nbox; ++_i55)
                if ((mask3i(_i55))) bud_aer_mas(_i55, nmascondsoaitins) = (bud_aer_mas(_i55, nmascondsoaitins) + deltami(_i55));
              for (int _i56 = 1; _i56 <= nbox; ++_i56)
                if ((mask3i(_i56))) ageterm1(_i56, mode_nuc_sol, jv) = deltami(_i56);
            }
          }
          if ((imode == mode_acc_sol)) {
            if ((((icp == cp_su)) && ((nmascondsuaccsol > 0)))) {
              for (int _i57 = 1; _i57 <= nbox; ++_i57)
                if ((mask3(_i57))) deltams(_i57) = ((delgc_cond(_i57, jv) * nc(_i57, imode)) / sumnc(_i57));
              for (int _i58 = 1; _i58 <= nbox; ++_i58)
                if ((mask3(_i58))) bud_aer_mas(_i58, nmascondsuaccsol) = (bud_aer_mas(_i58, nmascondsuaccsol) + deltams(_i58));
            }
            if (((((icp == cp_su)) && ((nmascondsuaccins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i59 = 1; _i59 <= nbox; ++_i59)
                if ((mask3i(_i59))) deltami(_i59) = ((delgc_cond(_i59, jv) * nc(_i59, mode_acc_insol)) / sumnc(_i59));
              for (int _i60 = 1; _i60 <= nbox; ++_i60)
                if ((mask3i(_i60))) bud_aer_mas(_i60, nmascondsuaccins) = (bud_aer_mas(_i60, nmascondsuaccins) + deltami(_i60));
              for (int _i61 = 1; _i61 <= nbox; ++_i61)
                if ((mask3i(_i61))) ageterm1(_i61, mode_ait_sol, jv) = deltami(_i61);
            }
            if (((msec_orgi > 0) && (jv == msec_orgi))) {
              throw std::runtime_error("ukca_conden: lines 569-576 not ported (not run in the BOMEX reference)");
            } else {
              if ((((icp == cp_oc)) && ((nmascondocaccsol > 0)))) {
                for (int _i62 = 1; _i62 <= nbox; ++_i62)
                  if ((mask3(_i62))) deltams(_i62) = ((delgc_cond(_i62, jv) * nc(_i62, imode)) / sumnc(_i62));
                for (int _i63 = 1; _i63 <= nbox; ++_i63)
                  if ((mask3(_i63))) bud_aer_mas(_i63, nmascondocaccsol) = (bud_aer_mas(_i63, nmascondocaccsol) + deltams(_i63));
              }
            }
            if (((((icp == cp_oc)) && ((nmascondocaccins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i64 = 1; _i64 <= nbox; ++_i64)
                if ((mask3i(_i64))) deltami(_i64) = ((delgc_cond(_i64, jv) * nc(_i64, mode_acc_insol)) / sumnc(_i64));
              for (int _i65 = 1; _i65 <= nbox; ++_i65)
                if ((mask3i(_i65))) bud_aer_mas(_i65, nmascondocaccins) = (bud_aer_mas(_i65, nmascondocaccins) + deltami(_i65));
              for (int _i66 = 1; _i66 <= nbox; ++_i66)
                if ((mask3i(_i66))) ageterm1(_i66, mode_ait_sol, jv) = deltami(_i66);
            }
            if (((((icp == cp_oc)) && ((nmascondocaccins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i67 = 1; _i67 <= nbox; ++_i67)
                if ((mask3i(_i67))) deltami(_i67) = ((delgc_cond(_i67, jv) * nc(_i67, mode_acc_insol)) / sumnc(_i67));
              for (int _i68 = 1; _i68 <= nbox; ++_i68)
                if ((mask3i(_i68))) bud_aer_mas(_i68, nmascondocaccins) = (bud_aer_mas(_i68, nmascondocaccins) + deltami(_i68));
              for (int _i69 = 1; _i69 <= nbox; ++_i69)
                if ((mask3i(_i69))) ageterm1(_i69, mode_ait_sol, jv) = deltami(_i69);
            }
            if ((((icp == cp_so)) && ((nmascondsoaccsol > 0)))) {
              for (int _i70 = 1; _i70 <= nbox; ++_i70)
                if ((mask3(_i70))) deltams(_i70) = ((delgc_cond(_i70, jv) * nc(_i70, imode)) / sumnc(_i70));
              for (int _i71 = 1; _i71 <= nbox; ++_i71)
                if ((mask3(_i71))) bud_aer_mas(_i71, nmascondsoaccsol) = (bud_aer_mas(_i71, nmascondsoaccsol) + deltams(_i71));
            }
            if (((((icp == cp_so)) && ((nmascondsoaccins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i72 = 1; _i72 <= nbox; ++_i72)
                if ((mask3i(_i72))) deltami(_i72) = ((delgc_cond(_i72, jv) * nc(_i72, mode_acc_insol)) / sumnc(_i72));
              for (int _i73 = 1; _i73 <= nbox; ++_i73)
                if ((mask3i(_i73))) bud_aer_mas(_i73, nmascondsoaccins) = (bud_aer_mas(_i73, nmascondsoaccins) + deltami(_i73));
              for (int _i74 = 1; _i74 <= nbox; ++_i74)
                if ((mask3i(_i74))) ageterm1(_i74, mode_ait_sol, jv) = deltami(_i74);
            }
          }
          if ((imode == mode_cor_sol)) {
            if ((((icp == cp_su)) && ((nmascondsucorsol > 0)))) {
              for (int _i75 = 1; _i75 <= nbox; ++_i75)
                if ((mask3(_i75))) deltams(_i75) = ((delgc_cond(_i75, jv) * nc(_i75, imode)) / sumnc(_i75));
              for (int _i76 = 1; _i76 <= nbox; ++_i76)
                if ((mask3(_i76))) bud_aer_mas(_i76, nmascondsucorsol) = (bud_aer_mas(_i76, nmascondsucorsol) + deltams(_i76));
            }
            if (((((icp == cp_su)) && ((nmascondsucorins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i77 = 1; _i77 <= nbox; ++_i77)
                if ((mask3i(_i77))) deltami(_i77) = ((delgc_cond(_i77, jv) * nc(_i77, mode_cor_insol)) / sumnc(_i77));
              for (int _i78 = 1; _i78 <= nbox; ++_i78)
                if ((mask3i(_i78))) bud_aer_mas(_i78, nmascondsucorins) = (bud_aer_mas(_i78, nmascondsucorins) + deltami(_i78));
              for (int _i79 = 1; _i79 <= nbox; ++_i79)
                if ((mask3i(_i79))) ageterm1(_i79, mode_acc_sol, jv) = deltami(_i79);
            }
            if (((((icp == cp_su)) && ((nmascondsusupins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i80 = 1; _i80 <= nbox; ++_i80)
                if ((mask4i(_i80))) deltami(_i80) = ((delgc_cond(_i80, jv) * nc(_i80, mode_sup_insol)) / sumnc(_i80));
              for (int _i81 = 1; _i81 <= nbox; ++_i81)
                if ((mask4i(_i81))) bud_aer_mas(_i81, nmascondsusupins) = (bud_aer_mas(_i81, nmascondsusupins) + deltami(_i81));
              for (int _i82 = 1; _i82 <= nbox; ++_i82)
                if ((mask4i(_i82))) ageterm1(_i82, mode_cor_sol, jv) = deltami(_i82);
            }
            if (((msec_orgi > 0) && (jv == msec_orgi))) {
              throw std::runtime_error("ukca_conden: lines 686-693 not ported (not run in the BOMEX reference)");
            } else {
              if ((((icp == cp_oc)) && ((nmascondoccorsol > 0)))) {
                for (int _i83 = 1; _i83 <= nbox; ++_i83)
                  if ((mask3(_i83))) deltams(_i83) = ((delgc_cond(_i83, jv) * nc(_i83, imode)) / sumnc(_i83));
                for (int _i84 = 1; _i84 <= nbox; ++_i84)
                  if ((mask3(_i84))) bud_aer_mas(_i84, nmascondoccorsol) = (bud_aer_mas(_i84, nmascondoccorsol) + deltams(_i84));
              }
            }
            if (((((icp == cp_oc)) && ((nmascondoccorins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i85 = 1; _i85 <= nbox; ++_i85)
                if ((mask3i(_i85))) deltami(_i85) = ((delgc_cond(_i85, jv) * nc(_i85, mode_cor_insol)) / sumnc(_i85));
              for (int _i86 = 1; _i86 <= nbox; ++_i86)
                if ((mask3i(_i86))) bud_aer_mas(_i86, nmascondoccorins) = (bud_aer_mas(_i86, nmascondoccorins) + deltami(_i86));
              for (int _i87 = 1; _i87 <= nbox; ++_i87)
                if ((mask3i(_i87))) ageterm1(_i87, mode_acc_sol, jv) = deltami(_i87);
            }
            if (((((icp == cp_oc)) && ((nmascondocsupins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i88 = 1; _i88 <= nbox; ++_i88)
                if ((mask4i(_i88))) deltami(_i88) = ((delgc_cond(_i88, jv) * nc(_i88, mode_sup_insol)) / sumnc(_i88));
              for (int _i89 = 1; _i89 <= nbox; ++_i89)
                if ((mask4i(_i89))) bud_aer_mas(_i89, nmascondocsupins) = (bud_aer_mas(_i89, nmascondocsupins) + deltami(_i89));
              for (int _i90 = 1; _i90 <= nbox; ++_i90)
                if ((mask4i(_i90))) ageterm1(_i90, mode_cor_sol, jv) = deltami(_i90);
            }
            if ((((icp == cp_so)) && ((nmascondsocorsol > 0)))) {
              for (int _i91 = 1; _i91 <= nbox; ++_i91)
                if ((mask3(_i91))) deltams(_i91) = ((delgc_cond(_i91, jv) * nc(_i91, imode)) / sumnc(_i91));
              for (int _i92 = 1; _i92 <= nbox; ++_i92)
                if ((mask3(_i92))) bud_aer_mas(_i92, nmascondsocorsol) = (bud_aer_mas(_i92, nmascondsocorsol) + deltams(_i92));
            }
            if (((((icp == cp_so)) && ((nmascondsocorins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i93 = 1; _i93 <= nbox; ++_i93)
                if ((mask3i(_i93))) deltami(_i93) = ((delgc_cond(_i93, jv) * nc(_i93, mode_cor_insol)) / sumnc(_i93));
              for (int _i94 = 1; _i94 <= nbox; ++_i94)
                if ((mask3i(_i94))) bud_aer_mas(_i94, nmascondsocorins) = (bud_aer_mas(_i94, nmascondsocorins) + deltami(_i94));
              for (int _i95 = 1; _i95 <= nbox; ++_i95)
                if ((mask3i(_i95))) ageterm1(_i95, mode_acc_sol, jv) = deltami(_i95);
            }
            if (((((icp == cp_so)) && ((nmascondsosupins > 0))) && (((*topmode) > mode_ait_insol)))) {
              for (int _i96 = 1; _i96 <= nbox; ++_i96)
                if ((mask4i(_i96))) deltami(_i96) = ((delgc_cond(_i96, jv) * nc(_i96, mode_sup_insol)) / sumnc(_i96));
              for (int _i97 = 1; _i97 <= nbox; ++_i97)
                if ((mask4i(_i97))) bud_aer_mas(_i97, nmascondsosupins) = (bud_aer_mas(_i97, nmascondsosupins) + deltami(_i97));
              for (int _i98 = 1; _i98 <= nbox; ++_i98)
                if ((mask4i(_i98))) ageterm1(_i98, mode_cor_sol, jv) = deltami(_i98);
            }
          }
          for (int _i99 = 1; _i99 <= nbox; ++_i99)
            if ((mask3(_i99))) md(_i99, imode, icp) = ((((md(_i99, imode, icp) * nd(_i99, imode)) + deltams(_i99))) / nd(_i99, imode));
          for (int _i100 = 1; _i100 <= nbox; ++_i100)
            if ((mask3(_i100))) mdt(_i100, imode) = ((((mdt(_i100, imode) * nd(_i100, imode)) + deltams(_i100))) / nd(_i100, imode));
        }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
