// ukca_aero_step (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_aero_step.hpp"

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
#include "physics/ukca/gen/ukca_check_md_nd.hpp"
#include "physics/ukca/gen/ukca_calc_drydiam.hpp"
#include "physics/ukca/gen/ukca_remode.hpp"
#include "physics/ukca/gen/ukca_volume_mode.hpp"
#include "physics/ukca/gen/ukca_impc_scav.hpp"
#include "physics/ukca/gen/ukca_impc_scav_dust_mod.hpp"
#include "physics/ukca/gen/ukca_rainout.hpp"
#include "physics/ukca/gen/ukca_cloudproc.hpp"
#include "physics/ukca/gen/ukca_ddepaer_incl_sedi_mod.hpp"
#include "physics/ukca/gen/ukca_calc_coag_kernel.hpp"
#include "physics/ukca/gen/ukca_conden.hpp"
#include "physics/ukca/gen/ukca_calcnucrate.hpp"
#include "physics/ukca/gen/ukca_coagwithnucl.hpp"
#include "physics/ukca/gen/ukca_ageing.hpp"

namespace lfric::physics::uk {

// ukca_aero_step (ukca_aero_step.f90 lines 46-1221)
void ukca_aero_step(int nbox, int nchemg, int nadvg, int nbudaer, double* nd_p, double* mdt_p, double* md_p, double* mdwat_p, double* s0g_p, double* drydp_p, double* wetdp_p, double* rhopar_p, double* dvol_p, double* wvol_p, double* sm_p, double* aird_p, double* airdm3_p, double* rhoa_p, double* mfpa_p, double* dvisc_p, double* t_p, double* tsqrt_p, double* rh_p, double* rh_clr_p, double* s_p, double* pmid_p, double* pupper_p, double* plower_p, double* zo3_p, double* zho2_p, double* zh2o2_p, double* ustr_p, double* znot_p, double* surtp_p, double* crain_p, double* drain_p, double* crain_up_p, double* csnow_p, double* dsnow_p, double* fconv_conv_p, double* lowcloud_p, double* vfac_p, double* clf_p, double* autoconv1d_p, double dtc, double dtz, int nmts, int nzts, int* lday_p, double act, double* bud_aer_mas_p, int rainout_on, int iextra_checks, int imscav_on, int wetox_on, int ddepaer_on, int sedi_on, int iso2wetoxbyo3, int dryox_in_aer, int wetox_in_aer, double* delso2_p, double* delso2_2_p, int cond_on, int nucl_on, int coag_on, int bln_on, int icoag, int imerge, int fine_no3_prod_on, int coarse_no3_prod_on, double hno3_uptake_coeff, int ifuchs, int idcmfp, int icondiam, int ibln, int i_nuc_method, int iactmethod, int iddepaer, int inucscav, int ichem, lg lcvrainout, lg l_dust_mp_slinn_impc_scav, int verbose, int checkmd_nd, int intraoff, int interoff, double* s0g_dot_condensable_p, double* lwc_p, double* clwc_p, double* pvol_p, double* pvol_wat_p, int* jlabove_p, int* ilscat_p, int* n_merge_1d_p, double* height_p, double* htpblg_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nmodes_sol;
  using ukca_mode_setup::nmodes_ins;
  using ukca_mode_setup::cp_su;
  using ukca_setup_indices::condensable;
  using ukca_setup_indices::condensable_choice;
  using ukca_setup_indices::mh2so4;
  using ukca_setup_indices::mm_gas;
  using ukca_setup_indices::msec_org;
  using ukca_setup_indices::nmasclprsuaccsol1;
  using ukca_setup_indices::nmasclprsuaccsol2;
  using ukca_setup_indices::nmasclprsucorsol1;
  using ukca_setup_indices::nmasclprsucorsol2;
  using ukca_setup_indices::nmasnuclsunucsol;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdwat{mdwat_p, 1, (nbox), 1, (nmodes)};
  V2<double> s0g{s0g_p, 1, (nbox), 1, (nadvg)};
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V2<double> rhopar{rhopar_p, 1, (nbox), 1, (nmodes)};
  V2<double> dvol{dvol_p, 1, (nbox), 1, (nmodes)};
  V2<double> wvol{wvol_p, 1, (nbox), 1, (nmodes)};
  V1<double> sm{sm_p, 1};
  V1<double> aird{aird_p, 1};
  V1<double> airdm3{airdm3_p, 1};
  V1<double> rhoa{rhoa_p, 1};
  V1<double> mfpa{mfpa_p, 1};
  V1<double> dvisc{dvisc_p, 1};
  V1<double> t{t_p, 1};
  V1<double> tsqrt{tsqrt_p, 1};
  V1<double> rh{rh_p, 1};
  V1<double> rh_clr{rh_clr_p, 1};
  V1<double> s{s_p, 1};
  V1<double> pmid{pmid_p, 1};
  V1<double> pupper{pupper_p, 1};
  V1<double> plower{plower_p, 1};
  V1<double> zo3{zo3_p, 1};
  V1<double> zho2{zho2_p, 1};
  V1<double> zh2o2{zh2o2_p, 1};
  V1<double> ustr{ustr_p, 1};
  V1<double> znot{znot_p, 1};
  V1<double> surtp{surtp_p, 1};
  V1<double> crain{crain_p, 1};
  V1<double> drain{drain_p, 1};
  V1<double> crain_up{crain_up_p, 1};
  V1<double> csnow{csnow_p, 1};
  V1<double> dsnow{dsnow_p, 1};
  V1<double> fconv_conv{fconv_conv_p, 1};
  V1<double> lowcloud{lowcloud_p, 1};
  V1<double> vfac{vfac_p, 1};
  V1<double> clf{clf_p, 1};
  V1<double> autoconv1d{autoconv1d_p, 1};
  V1<int> lday{lday_p, 1};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  V1<double> delso2{delso2_p, 1};
  V1<double> delso2_2{delso2_2_p, 1};
  V2<double> s0g_dot_condensable{s0g_dot_condensable_p, 1, (nbox), 1, (nchemg)};
  V1<double> lwc{lwc_p, 1};
  V1<double> clwc{clwc_p, 1};
  V3<double> pvol{pvol_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> pvol_wat{pvol_wat_p, 1, (nbox), 1, (nmodes)};
  V1<int> jlabove{jlabove_p, 1};
  V1<int> ilscat{ilscat_p, 1};
  V2<int> n_merge_1d{n_merge_1d_p, 1, (nbox), 1, (nmodes)};
  V1<double> height{height_p, 1};
  V1<double> htpblg{htpblg_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_AERO_STEP";
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int jv = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int cp_so4 = uninit_value<int>();
  [[maybe_unused]] int cp_sec_org = uninit_value<int>();
  [[maybe_unused]] int imts = uninit_value<int>();
  [[maybe_unused]] int izts = uninit_value<int>();
  [[maybe_unused]] A1<double> so2(1, nbox);
  [[maybe_unused]] A1<double> h2o2(1, nbox);
  [[maybe_unused]] A1<double> h2so4(1, nbox);
  [[maybe_unused]] A1<double> sec_org(1, nbox);
  [[maybe_unused]] A1<double> delh2o2(1, nbox);
  [[maybe_unused]] A1<double> so2_vmr(1, nbox);
  [[maybe_unused]] A2<double> gc(1, nbox, 1, nchemg);
  [[maybe_unused]] A2<double> gcold(1, nbox, 1, nchemg);
  [[maybe_unused]] A2<double> delgc_cond(1, nbox, 1, nchemg);
  [[maybe_unused]] A2<double> delgc_nucl(1, nbox, 1, nchemg);
  [[maybe_unused]] A1<double> deltas0g(1, nbox);
  [[maybe_unused]] A1<double> delh2so4_nucl(1, nbox);
  [[maybe_unused]] A3<double> ageterm1(1, nbox, 1, nmodes_ins, 1, nchemg);
  [[maybe_unused]] A4<double> ageterm2(1, nbox, 1, nmodes_sol, 1, nmodes_ins, 1, glomap_variables.ncp);
  [[maybe_unused]] double s0g_to_gc = uninit_value<double>();
  [[maybe_unused]] double s0g_to_gc_sec_org = uninit_value<double>();
  [[maybe_unused]] A1<double> frac_aq_acc(1, nbox);
  [[maybe_unused]] A1<double> frac_aq_cor(1, nbox);
  [[maybe_unused]] A1<double> totwetox(1, nbox);
  [[maybe_unused]] A2<double> kii_arr(1, nbox, 1, nmodes);
  [[maybe_unused]] A3<double> kij_arr(1, nbox, 1, nmodes, 1, nmodes);
  std::string process;
  std::string strizts;
  [[maybe_unused]] A1<lg> mask(1, nbox);
  [[maybe_unused]] A1<lg> mask1(1, nbox);
  [[maybe_unused]] A1<lg> mask2(1, nbox);
  [[maybe_unused]] A1<lg> mask3(1, nbox);
  [[maybe_unused]] A1<double> s_cond_s(1, nbox);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mm = glomap_variables.mm.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  if ((checkmd_nd == 1)) {
    process = "At start of UKCA_AERO_STEP    ";
    ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
  }
  if ((verbose >= 2)) {
    throw std::runtime_error("ukca_aero_step: lines 546-548 not ported (not run in the BOMEX reference)");
  }
  ukca_calc_drydiam(nbox, glomap_variables, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
  ukca_remode(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), imerge, ptr(bud_aer_mas), ptr(n_merge_1d), ptr(pmid));
  if ((checkmd_nd == 1)) {
    process = "Done UKCA_REMODE (1st call)   ";
    ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
  }
  if ((verbose >= 2)) {
    throw std::runtime_error("ukca_aero_step: lines 566-568 not ported (not run in the BOMEX reference)");
  }
  ukca_calc_drydiam(nbox, glomap_variables, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
  ukca_volume_mode(glomap_variables, nbox, ptr(nd), ptr(md), ptr(mdt), ptr(rh_clr), ptr(dvol), ptr(drydp), ptr(t), ptr(pmid), ptr(s), ptr(mdwat), ptr(wvol), ptr(wetdp), ptr(rhopar), ptr(pvol), ptr(pvol_wat));
  if ((imscav_on == 1)) {
    ukca_impc_scav(nbox, nbudaer, ptr(nd), ptr(md), ptr(crain), ptr(drain), ptr(csnow), ptr(dsnow), ptr(wetdp), dtc, l_dust_mp_slinn_impc_scav, ptr(bud_aer_mas));
    if (l_dust_mp_slinn_impc_scav) {
      ukca_impc_scav_dust(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(crain), ptr(drain), ptr(wetdp), dtc, ptr(bud_aer_mas), iextra_checks);
    }
    if ((checkmd_nd == 1)) {
      process = "Done impaction scavenging     ";
      ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
    }
    if ((verbose >= 2)) {
      throw std::runtime_error("ukca_aero_step: lines 597-599 not ported (not run in the BOMEX reference)");
    }
  }
  if ((rainout_on == 1)) {
    ukca_rainout(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(fconv_conv), ptr(crain), ptr(crain_up), ptr(clwc), ptr(clf), ptr(autoconv1d), ptr(t), dtc, ptr(bud_aer_mas), inucscav, lcvrainout, ptr(wetdp));
    if ((checkmd_nd == 1)) {
      process = "Done nucleation scavenging    ";
      ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
    }
    if ((verbose >= 2)) {
      throw std::runtime_error("ukca_aero_step: lines 617-619 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ichem == 1)) {
    for (int _i1 = 1; _i1 <= nbox; ++_i1)
      frac_aq_acc(_i1) = 0.0;
    for (int _i2 = 1; _i2 <= nbox; ++_i2)
      frac_aq_cor(_i2) = 0.0;
    if ((wetox_on == 1)) {
      for (int _i3 = 1; _i3 <= nbox; ++_i3)
        so2(_i3) = 0.0;
      for (int _i4 = 1; _i4 <= nbox; ++_i4)
        h2o2(_i4) = 0.0;
      for (int _i5 = 1; _i5 <= nbox; ++_i5)
        delh2o2(_i5) = 0.0;
      if ((wetox_in_aer == 1)) {
        throw std::runtime_error("ukca_aero_step: lines 640-716 not ported (not run in the BOMEX reference)");
      }
    } else {
      for (int _i6 = 1; _i6 <= nbox; ++_i6)
        delso2(_i6) = 0.0;
      for (int _i7 = 1; _i7 <= nbox; ++_i7)
        delso2_2(_i7) = 0.0;
    }
    for (int _i8 = 1; _i8 <= nbox; ++_i8)
      totwetox(_i8) = (delso2(_i8) + delso2_2(_i8));
    if ((iactmethod > 0)) {
      ukca_cloudproc(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(lowcloud), ptr(vfac), act, iactmethod, ptr(bud_aer_mas));
    }
    for (int _i9 = 1; _i9 <= nbox; ++_i9)
      mask1(_i9) = ((((nd(_i9, 3) + nd(_i9, 4))) > num_eps(4)));
    for (int _i10 = 1; _i10 <= nbox; ++_i10)
      mask2(_i10) = ((mask1(_i10) && ((nd(_i10, 3) > num_eps(3)))));
    for (int _i11 = 1; _i11 <= nbox; ++_i11)
      mask3(_i11) = ((mask1(_i11) && ((nd(_i11, 4) > num_eps(4)))));
    for (int _i12 = 1; _i12 <= nbox; ++_i12)
      if ((mask1(_i12))) frac_aq_acc(_i12) = (nd(_i12, 3) / ((nd(_i12, 3) + nd(_i12, 4))));
    for (int _i13 = 1; _i13 <= nbox; ++_i13)
      if ((mask1(_i13))) frac_aq_cor(_i13) = (nd(_i13, 4) / ((nd(_i13, 3) + nd(_i13, 4))));
    for (int _i14 = 1; _i14 <= nbox; ++_i14)
      if ((mask2(_i14))) md(_i14, 3, cp_su) = ((((md(_i14, 3, cp_su) * nd(_i14, 3)) + (frac_aq_acc(_i14) * totwetox(_i14)))) / nd(_i14, 3));
    for (int _i15 = 1; _i15 <= nbox; ++_i15)
      if ((mask2(_i15))) mdt(_i15, 3) = ((((mdt(_i15, 3) * nd(_i15, 3)) + (frac_aq_acc(_i15) * totwetox(_i15)))) / nd(_i15, 3));
    if ((nmasclprsuaccsol1 > 0)) {
      for (int _i16 = 1; _i16 <= nbox; ++_i16)
        if ((mask2(_i16))) bud_aer_mas(_i16, nmasclprsuaccsol1) = (((frac_aq_acc(_i16) * delso2(_i16)) * sm(_i16)) / aird(_i16));
    }
    if ((nmasclprsuaccsol2 > 0)) {
      for (int _i17 = 1; _i17 <= nbox; ++_i17)
        if ((mask2(_i17))) bud_aer_mas(_i17, nmasclprsuaccsol2) = (((frac_aq_acc(_i17) * delso2_2(_i17)) * sm(_i17)) / aird(_i17));
    }
    for (int _i18 = 1; _i18 <= nbox; ++_i18)
      if ((mask3(_i18))) md(_i18, 4, cp_su) = ((((md(_i18, 4, cp_su) * nd(_i18, 4)) + (frac_aq_cor(_i18) * totwetox(_i18)))) / nd(_i18, 4));
    for (int _i19 = 1; _i19 <= nbox; ++_i19)
      if ((mask3(_i19))) mdt(_i19, 4) = ((((mdt(_i19, 4) * nd(_i19, 4)) + (frac_aq_cor(_i19) * totwetox(_i19)))) / nd(_i19, 4));
    if ((nmasclprsucorsol1 > 0)) {
      for (int _i20 = 1; _i20 <= nbox; ++_i20)
        if ((mask3(_i20))) bud_aer_mas(_i20, nmasclprsucorsol1) = (((frac_aq_cor(_i20) * delso2(_i20)) * sm(_i20)) / aird(_i20));
    }
    if ((nmasclprsucorsol2 > 0)) {
      for (int _i21 = 1; _i21 <= nbox; ++_i21)
        if ((mask3(_i21))) bud_aer_mas(_i21, nmasclprsucorsol2) = (((frac_aq_cor(_i21) * delso2_2(_i21)) * sm(_i21)) / aird(_i21));
    }
    if ((checkmd_nd == 1)) {
      process = "Done aqueous phase chemistry  ";
      ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
    }
    if ((verbose >= 2)) {
      throw std::runtime_error("ukca_aero_step: lines 800-802 not ported (not run in the BOMEX reference)");
    }
  }
  if ((ddepaer_on == 1)) {
    if ((iddepaer == 1)) {
      throw std::runtime_error("ukca_aero_step: lines 810-812 not ported (not run in the BOMEX reference)");
    }
    if ((iddepaer == 2)) {
      ukca_ddepaer_incl_sedi(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(rhopar), ptr(znot), dtc, ptr(wetdp), ptr(ustr), ptr(pmid), ptr(pupper), ptr(plower), ptr(t), ptr(surtp), ptr(rhoa), ptr(mfpa), ptr(dvisc), ptr(bud_aer_mas), ptr(jlabove), ptr(ilscat), sedi_on, ptr(sm));
    }
    if ((checkmd_nd == 1)) {
      process = "Done aerosol dry deposition   ";
      ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
    }
    if ((verbose >= 2)) {
      throw std::runtime_error("ukca_aero_step: lines 829-831 not ported (not run in the BOMEX reference)");
    }
  }
  { const int _e22 = nmts;
  for (imts = 1; imts <= _e22; ++imts) {
    if ((ichem == 1)) {
      { const int _e23 = nchemg;
      for (jv = 1; jv <= _e23; ++jv) {
        if (condensable(jv)) {
          icp = condensable_choice(jv);
          s0g_to_gc = (mm_gas(jv) / mm(icp));
          for (int _i24 = 1; _i24 <= nbox; ++_i24)
            mask(_i24) = ((s0g(_i24, jv) > 0.0));
          for (int _i25 = 1; _i25 <= nbox; ++_i25)
            if ((mask(_i25))) gc(_i25, jv) = (((s0g_to_gc * s0g(_i25, jv)) * aird(_i25)) / sm(_i25));
          for (int _i26 = 1; _i26 <= nbox; ++_i26)
            if (((!mask(_i26)))) gc(_i26, jv) = 0.0;
          for (int _i27 = 1; _i27 <= nbox; ++_i27)
            gcold(_i27, jv) = gc(_i27, jv);
        }
      } }
    }
    if ((coag_on == 1)) {
      ukca_calc_coag_kernel(nbox, ptr(kii_arr), ptr(kij_arr), ptr(drydp), ptr(dvol), ptr(wetdp), ptr(wvol), ptr(rhopar), ptr(mfpa), ptr(dvisc), ptr(t), coag_on, icoag);
    } else {
      for (int _i29 = 1; _i29 <= nmodes; ++_i29)
        for (int _i28 = 1; _i28 <= nbox; ++_i28)
          kii_arr(_i28, _i29) = 0.0;
      for (int _i32 = 1; _i32 <= nmodes; ++_i32)
        for (int _i31 = 1; _i31 <= nmodes; ++_i31)
          for (int _i30 = 1; _i30 <= nbox; ++_i30)
            kij_arr(_i30, _i31, _i32) = 0.0;
    }
    { const int _e33 = nzts;
    for (izts = 1; izts <= _e33; ++izts) {
      if ((verbose >= 2)) {
        throw std::runtime_error("ukca_aero_step: lines 892-896 not ported (not run in the BOMEX reference)");
      }
      if ((ichem == 1)) {
        if ((dryox_in_aer > 0)) {
          { const int _e34 = nchemg;
          for (jv = 1; jv <= _e34; ++jv) {
            if (condensable(jv)) {
              icp = condensable_choice(jv);
              s0g_to_gc = (mm_gas(jv) / mm(icp));
              for (int _i35 = 1; _i35 <= nbox; ++_i35)
                gc(_i35, jv) = (gc(_i35, jv) + (((dtz * s0g_dot_condensable(_i35, jv)) * aird(_i35)) * s0g_to_gc));
            }
          } }
          if ((verbose >= 2)) {
            throw std::runtime_error("ukca_aero_step: lines 925-929 not ported (not run in the BOMEX reference)");
          }
        }
        if ((cond_on == 1)) {
          ukca_conden(nbox, nchemg, nbudaer, ifuchs, idcmfp, icondiam, ptr(nd), ptr(tsqrt), ptr(rhoa), ptr(airdm3), dtz, ptr(wetdp), ptr(pmid), ptr(t), ptr(md), ptr(mdt), ptr(gc), ptr(bud_aer_mas), ptr(delgc_cond), ptr(ageterm1), ptr(s_cond_s));
          if ((verbose >= 2)) {
            throw std::runtime_error("ukca_aero_step: lines 942-946 not ported (not run in the BOMEX reference)");
          }
          if ((checkmd_nd == 1)) {
            process = "Done conden of H2SO4 & Sec_Org";
            ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
          }
          if ((verbose >= 2)) {
            throw std::runtime_error("ukca_aero_step: lines 955-957 not ported (not run in the BOMEX reference)");
          }
        } else {
          for (int _i38 = 1; _i38 <= nchemg; ++_i38)
            for (int _i37 = 1; _i37 <= nmodes_ins; ++_i37)
              for (int _i36 = 1; _i36 <= nbox; ++_i36)
                ageterm1(_i36, _i37, _i38) = 0.0;
        }
        if ((fine_no3_prod_on == 1)) {
          throw std::runtime_error("ukca_aero_step: lines 966-978 not ported (not run in the BOMEX reference)");
        }
        if ((coarse_no3_prod_on == 1)) {
          throw std::runtime_error("ukca_aero_step: lines 983-995 not ported (not run in the BOMEX reference)");
        }
        if ((nucl_on == 1)) {
          if ((mh2so4 > 0)) {
            cp_so4 = condensable_choice(mh2so4);
            if ((cp_so4 > 0)) {
              s0g_to_gc = (mm_gas(mh2so4) / mm(cp_so4));
              for (int _i39 = 1; _i39 <= nbox; ++_i39)
                mask(_i39) = ((gc(_i39, mh2so4) > 0.0));
              for (int _i40 = 1; _i40 <= nbox; ++_i40)
                if ((mask(_i40))) h2so4(_i40) = (gc(_i40, mh2so4) / s0g_to_gc);
              for (int _i41 = 1; _i41 <= nbox; ++_i41)
                if (((!mask(_i41)))) h2so4(_i41) = 0.0;
              cp_sec_org = condensable_choice(msec_org);
              s0g_to_gc_sec_org = (mm_gas(msec_org) / mm(cp_sec_org));
              if ((msec_org > 0)) {
                for (int _i42 = 1; _i42 <= nbox; ++_i42)
                  sec_org(_i42) = (gc(_i42, msec_org) / s0g_to_gc_sec_org);
              } else {
                for (int _i43 = 1; _i43 <= nbox; ++_i43)
                  sec_org(_i43) = 0.0;
              }
              ukca_calcnucrate(nbox, dtz, ptr(t), ptr(s), ptr(rh), ptr(aird), ptr(h2so4), ptr(delh2so4_nucl), ptr(sec_org), bln_on, ibln, i_nuc_method, ptr(height), ptr(htpblg), ptr(s_cond_s));
              for (int _i44 = 1; _i44 <= nbox; ++_i44)
                mask(_i44) = ((h2so4(_i44) > 0.0));
              for (int _i45 = 1; _i45 <= nbox; ++_i45)
                if ((mask(_i45))) gc(_i45, mh2so4) = (h2so4(_i45) * s0g_to_gc);
              for (int _i46 = 1; _i46 <= nbox; ++_i46)
                if (((!mask(_i46)))) gc(_i46, mh2so4) = 0.0;
              for (int _i47 = 1; _i47 <= nbox; ++_i47)
                delgc_nucl(_i47, mh2so4) = (delh2so4_nucl(_i47) * s0g_to_gc);
              if ((nmasnuclsunucsol > 0)) {
                for (int _i48 = 1; _i48 <= nbox; ++_i48)
                  bud_aer_mas(_i48, nmasnuclsunucsol) = (bud_aer_mas(_i48, nmasnuclsunucsol) + delgc_nucl(_i48, mh2so4));
              }
              if ((verbose >= 2)) {
                throw std::runtime_error("ukca_aero_step: lines 1065-1070 not ported (not run in the BOMEX reference)");
              }
            } else {
              throw std::runtime_error("ukca_aero_step: lines 1073-1078 not ported (not run in the BOMEX reference)");
            }
          } else {
            throw std::runtime_error("ukca_aero_step: lines 1082-1087 not ported (not run in the BOMEX reference)");
          }
        } else {
          throw std::runtime_error("ukca_aero_step: lines 1091-1091 not ported (not run in the BOMEX reference)");
        }
      } else {
        throw std::runtime_error("ukca_aero_step: lines 1094-1094 not ported (not run in the BOMEX reference)");
      }
      if ((verbose >= 2)) {
        throw std::runtime_error("ukca_aero_step: lines 1098-1100 not ported (not run in the BOMEX reference)");
      }
      if ((((coag_on == 1)) || ((nucl_on == 1)))) {
        if ((verbose >= 2)) {
          throw std::runtime_error("ukca_aero_step: lines 1106-1108 not ported (not run in the BOMEX reference)");
        }
        ukca_coagwithnucl(nbox, nchemg, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(delgc_nucl), dtz, ptr(ageterm2), intraoff, interoff, ptr(bud_aer_mas), ptr(kii_arr), ptr(kij_arr), iextra_checks);
        if ((checkmd_nd == 1)) {
          process = "Done combined coag./nucleation";
          ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
        }
        if ((verbose >= 2)) {
          throw std::runtime_error("ukca_aero_step: lines 1123-1135 not ported (not run in the BOMEX reference)");
        }
      } else {
        for (int _i52 = 1; _i52 <= glomap_variables.ncp; ++_i52)
          for (int _i51 = 1; _i51 <= nmodes_ins; ++_i51)
            for (int _i50 = 1; _i50 <= nmodes_sol; ++_i50)
              for (int _i49 = 1; _i49 <= nbox; ++_i49)
                ageterm2(_i49, _i50, _i51, _i52) = 0.0;
      }
      ukca_ageing(nbox, nchemg, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(ageterm1), ptr(ageterm2), ptr(wetdp), ptr(bud_aer_mas));
      if ((checkmd_nd == 1)) {
        process = "Done ageing of insoluble modes";
        ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
      }
      if ((verbose >= 2)) {
        throw std::runtime_error("ukca_aero_step: lines 1151-1153 not ported (not run in the BOMEX reference)");
      }
    } }
    ukca_calc_drydiam(nbox, glomap_variables, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
    ukca_volume_mode(glomap_variables, nbox, ptr(nd), ptr(md), ptr(mdt), ptr(rh_clr), ptr(dvol), ptr(drydp), ptr(t), ptr(pmid), ptr(s), ptr(mdwat), ptr(wvol), ptr(wetdp), ptr(rhopar), ptr(pvol), ptr(pvol_wat));
    ukca_remode(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), imerge, ptr(bud_aer_mas), ptr(n_merge_1d), ptr(pmid));
    if ((checkmd_nd == 1)) {
      process = "Done UKCA_REMODE              ";
      ukca_check_md_nd(nbox, std::string(process), ptr(nd), ptr(md), ptr(mdt));
    }
    if ((verbose >= 2)) {
      throw std::runtime_error("ukca_aero_step: lines 1178-1180 not ported (not run in the BOMEX reference)");
    }
    ukca_calc_drydiam(nbox, glomap_variables, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
    ukca_volume_mode(glomap_variables, nbox, ptr(nd), ptr(md), ptr(mdt), ptr(rh_clr), ptr(dvol), ptr(drydp), ptr(t), ptr(pmid), ptr(s), ptr(mdwat), ptr(wvol), ptr(wetdp), ptr(rhopar), ptr(pvol), ptr(pvol_wat));
    if ((ichem == 1)) {
      { const int _e53 = nchemg;
      for (jv = 1; jv <= _e53; ++jv) {
        if (condensable(jv)) {
          icp = condensable_choice(jv);
          s0g_to_gc = (mm_gas(jv) / mm(icp));
          for (int _i54 = 1; _i54 <= nbox; ++_i54)
            deltas0g(_i54) = ((((gc(_i54, jv) - gcold(_i54, jv))) * ((sm(_i54) / aird(_i54)))) / s0g_to_gc);
          for (int _i55 = 1; _i55 <= nbox; ++_i55)
            mask(_i55) = ((deltas0g(_i55) < (-s0g(_i55, jv))));
          for (int _i56 = 1; _i56 <= nbox; ++_i56)
            if ((mask(_i56))) deltas0g(_i56) = (-s0g(_i56, jv));
          for (int _i57 = 1; _i57 <= nbox; ++_i57)
            s0g(_i57, jv) = (s0g(_i57, jv) + deltas0g(_i57));
        }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
