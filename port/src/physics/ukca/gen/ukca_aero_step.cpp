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
#include "physics/ukca/gen/ukca_check_md_nd.hpp"
#include "physics/ukca/gen/ukca_calc_drydiam.hpp"
#include "physics/ukca/gen/ukca_remode.hpp"
#include "physics/ukca/gen/ukca_volume_mode.hpp"
#include "physics/ukca/gen/ukca_impc_scav.hpp"
#include "physics/ukca/gen/ukca_impc_scav_dust_mod.hpp"
#include "physics/ukca/gen/ukca_rainout.hpp"
#include "physics/ukca/gen/ukca_ddepaer_incl_sedi_mod.hpp"

namespace lfric::physics::uk {

// ukca_aero_step (ukca_aero_step.f90 lines 46-1221)
void ukca_aero_step(int nbox, int nchemg, int nadvg, int nbudaer, double* nd_p, double* mdt_p, double* md_p, double* mdwat_p, double* s0g_p, double* drydp_p, double* wetdp_p, double* rhopar_p, double* dvol_p, double* wvol_p, double* sm_p, double* aird_p, double* airdm3_p, double* rhoa_p, double* mfpa_p, double* dvisc_p, double* t_p, double* tsqrt_p, double* rh_p, double* rh_clr_p, double* s_p, double* pmid_p, double* pupper_p, double* plower_p, double* zo3_p, double* zho2_p, double* zh2o2_p, double* ustr_p, double* znot_p, double* surtp_p, double* crain_p, double* drain_p, double* crain_up_p, double* csnow_p, double* dsnow_p, double* fconv_conv_p, double* lowcloud_p, double* vfac_p, double* clf_p, double* autoconv1d_p, double dtc, double dtz, int nmts, int nzts, int* lday_p, double act, double* bud_aer_mas_p, int rainout_on, int iextra_checks, int imscav_on, int wetox_on, int ddepaer_on, int sedi_on, int iso2wetoxbyo3, int dryox_in_aer, int wetox_in_aer, double* delso2_p, double* delso2_2_p, int cond_on, int nucl_on, int coag_on, int bln_on, int icoag, int imerge, int fine_no3_prod_on, int coarse_no3_prod_on, double hno3_uptake_coeff, int ifuchs, int idcmfp, int icondiam, int ibln, int i_nuc_method, int iactmethod, int iddepaer, int inucscav, int ichem, lg lcvrainout, lg l_dust_mp_slinn_impc_scav, int verbose, int checkmd_nd, int intraoff, int interoff, double* s0g_dot_condensable_p, double* lwc_p, double* clwc_p, double* pvol_p, double* pvol_wat_p, int* jlabove_p, int* ilscat_p, int* n_merge_1d_p, double* height_p, double* htpblg_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::nmodes_sol;
  using ukca_mode_setup::nmodes_ins;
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
    throw std::runtime_error("ukca_aero_step: lines 628-803 not ported (not run in the BOMEX reference)");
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
  { const int _e1 = nmts;
  for (imts = 1; imts <= _e1; ++imts) {
    if ((ichem == 1)) {
      throw std::runtime_error("ukca_aero_step: lines 843-871 not ported (not run in the BOMEX reference)");
    }
    if ((coag_on == 1)) {
      throw std::runtime_error("ukca_aero_step: lines 881-883 not ported (not run in the BOMEX reference)");
    } else {
      for (int _i3 = 1; _i3 <= nmodes; ++_i3)
        for (int _i2 = 1; _i2 <= nbox; ++_i2)
          kii_arr(_i2, _i3) = 0.0;
      for (int _i6 = 1; _i6 <= nmodes; ++_i6)
        for (int _i5 = 1; _i5 <= nmodes; ++_i5)
          for (int _i4 = 1; _i4 <= nbox; ++_i4)
            kij_arr(_i4, _i5, _i6) = 0.0;
    }
    { const int _e7 = nzts;
    for (izts = 1; izts <= _e7; ++izts) {
      throw std::runtime_error("ukca_aero_step: lines 891-1154 not ported (not run in the BOMEX reference)");
    } }
    ukca_calc_drydiam(nbox, glomap_variables, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
    ukca_volume_mode(glomap_variables, nbox, ptr(nd), ptr(md), ptr(mdt), ptr(rh_clr), ptr(dvol), ptr(drydp), ptr(t), ptr(pmid), ptr(s), ptr(mdwat), ptr(wvol), ptr(wetdp), ptr(rhopar), ptr(pvol), ptr(pvol_wat));
    ukca_remode(nbox, nbudaer, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), imerge, ptr(bud_aer_mas), ptr(n_merge_1d), ptr(pmid));
    if ((checkmd_nd == 1)) {
      throw std::runtime_error("ukca_aero_step: lines 1173-1174 not ported (not run in the BOMEX reference)");
    }
    if ((verbose >= 2)) {
      throw std::runtime_error("ukca_aero_step: lines 1178-1180 not ported (not run in the BOMEX reference)");
    }
    ukca_calc_drydiam(nbox, glomap_variables, ptr(nd), ptr(md), ptr(mdt), ptr(drydp), ptr(dvol));
    ukca_volume_mode(glomap_variables, nbox, ptr(nd), ptr(md), ptr(mdt), ptr(rh_clr), ptr(dvol), ptr(drydp), ptr(t), ptr(pmid), ptr(s), ptr(mdwat), ptr(wvol), ptr(wetdp), ptr(rhopar), ptr(pvol), ptr(pvol_wat));
    if ((ichem == 1)) {
      throw std::runtime_error("ukca_aero_step: lines 1194-1213 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
