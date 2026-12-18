// ukca_rainout (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_rainout.hpp"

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
#include "physics/ukca/gen/umerf_mod.hpp"

namespace lfric::physics::uk {

// ukca_rainout (ukca_rainout.f90 lines 47-652)
void ukca_rainout(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* fconv_conv_p, double* crain_p, double* crain_up_p, double* clwc_p, double* clf_p, double* autoconv1d_p, double* t_p, double dtc, double* bud_aer_mas_p, int inucscav, lg lcvrainout, double* wetdp_p) {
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
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_mode_setup::mode_cor_sol;
  using ukca_mode_setup::mode_ait_insol;
  using ukca_mode_setup::mode_acc_insol;
  using ukca_mode_setup::mode_cor_insol;
  using ukca_mode_setup::mode_sup_insol;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_nn;
  using ukca_mode_setup::cp_mp;
  using ukca_setup_indices::nmasnuscsunucsol;
  using ukca_setup_indices::nmasnuscsuaitsol;
  using ukca_setup_indices::nmasnuscsuaccsol;
  using ukca_setup_indices::nmasnuscsucorsol;
  using ukca_setup_indices::nmasnuscbcaitsol;
  using ukca_setup_indices::nmasnuscbcaccsol;
  using ukca_setup_indices::nmasnuscbccorsol;
  using ukca_setup_indices::nmasnuscbcaitins;
  using ukca_setup_indices::nmasnuscocnucsol;
  using ukca_setup_indices::nmasnuscocaitsol;
  using ukca_setup_indices::nmasnuscocaccsol;
  using ukca_setup_indices::nmasnuscoccorsol;
  using ukca_setup_indices::nmasnuscocaitins;
  using ukca_setup_indices::nmasnuscssaccsol;
  using ukca_setup_indices::nmasnuscsscorsol;
  using ukca_setup_indices::nmasnuscduaccsol;
  using ukca_setup_indices::nmasnuscducorsol;
  using ukca_setup_indices::nmasnuscduaccins;
  using ukca_setup_indices::nmasnuscducorins;
  using ukca_setup_indices::nmasnuscdusupins;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V1<double> fconv_conv{fconv_conv_p, 1};
  V1<double> crain{crain_p, 1};
  V1<double> crain_up{crain_up_p, 1};
  V1<double> clwc{clwc_p, 1};
  V1<double> clf{clf_p, 1};
  V1<double> autoconv1d{autoconv1d_p, 1};
  V1<double> t{t_p, 1};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  const int i_none = 0;
  const int i_conv = 1;
  const int i_dynm = 2;
  const int i_both = 3;
  const double nscavact = 103.0e-9;
  const double fconv_dyn = 0.9999;
  const double fbox_conv = 0.3;
  const double rain_frac = 0.3;
  const double tice = 258.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_RAINOUT";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] V1<int> modesol;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int* topmode = nullptr;
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int switch_ = uninit_value<int>();
  [[maybe_unused]] A1<double> rscav(1, nmodes);
  [[maybe_unused]] A1<double> rscavm(1, nmodes);
  [[maybe_unused]] double deln = uninit_value<double>();
  [[maybe_unused]] double deln0 = uninit_value<double>();
  [[maybe_unused]] double deln0_conv = uninit_value<double>();
  [[maybe_unused]] double ndnew = uninit_value<double>();
  [[maybe_unused]] double tau_conv_conv = uninit_value<double>();
  [[maybe_unused]] double tau_conv_dyn = uninit_value<double>();
  [[maybe_unused]] double beta = uninit_value<double>();
  [[maybe_unused]] double craindiff = uninit_value<double>();
  [[maybe_unused]] double lnratn = uninit_value<double>();
  [[maybe_unused]] double erfnum = uninit_value<double>();
  [[maybe_unused]] double frac_n = uninit_value<double>();
  [[maybe_unused]] double log2sg = uninit_value<double>();
  [[maybe_unused]] double lnratm = uninit_value<double>();
  [[maybe_unused]] double erfmas = uninit_value<double>();
  [[maybe_unused]] double frac_m = uninit_value<double>();
  [[maybe_unused]] A1<double> dm(1, glomap_variables.ncp);
  [[maybe_unused]] double scav1 = uninit_value<double>();
  [[maybe_unused]] double scav2 = uninit_value<double>();
  [[maybe_unused]] double scav1m = uninit_value<double>();
  [[maybe_unused]] double scav2m = uninit_value<double>();
  [[maybe_unused]] double dp = uninit_value<double>();
  [[maybe_unused]] double dp2 = uninit_value<double>();
  [[maybe_unused]] double maxfracn = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mode = glomap_variables.mode.view();
  modesol = glomap_variables.modesol.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  sigmag = glomap_variables.sigmag.view();
  topmode = &glomap_variables.topmode;
  maxfracn = 0.90;
  tau_conv_dyn = (((-(6.0 * 3600.0))) / (std::log((1.0 - fconv_dyn))));
  { const int _e1 = nbox;
  for (jl = 1; jl <= _e1; ++jl) {
    if ((((inucscav == 1)) || ((inucscav == 3)))) {
      imode = mode_ait_sol;
      dp = wetdp(jl, imode);
      if ((nd(jl, imode) > num_eps(imode))) {
        lnratn = std::log(((nscavact * 2.0) / dp));
        erfnum = ((lnratn / std::sqrt(2.0)) / std::log(sigmag(imode)));
        frac_n = (0.5 * ((1.0 + umerf(erfnum))));
        if ((frac_n > maxfracn)) {
          scav1 = 0.0;
          scav1m = 0.0;
        } else {
          scav1 = (1.0 - frac_n);
          log2sg = (std::log(sigmag(imode)) * std::log(sigmag(imode)));
          dp2 = std::exp((std::log(dp) + (3.0 * log2sg)));
          lnratm = std::log(((nscavact * 2.0) / dp2));
          erfmas = ((lnratm / std::sqrt(2.0)) / std::log(sigmag(imode)));
          frac_m = (0.5 * ((1.0 + umerf(erfmas))));
          scav1m = (1.0 - frac_m);
        }
      } else {
        scav1 = 0.0;
        scav1m = 0.0;
      }
      imode = mode_acc_sol;
      dp = wetdp(jl, imode);
      if ((nd(jl, imode) > num_eps(imode))) {
        lnratn = std::log(((nscavact * 2.0) / dp));
        erfnum = ((lnratn / std::sqrt(2.0)) / std::log(sigmag(imode)));
        frac_n = (0.5 * ((1.0 + umerf(erfnum))));
        if ((frac_n > maxfracn)) {
          scav2 = 0.0;
          scav2m = 0.0;
        } else {
          scav2 = (1.0 - frac_n);
          log2sg = (std::log(sigmag(imode)) * std::log(sigmag(imode)));
          dp2 = std::exp((std::log(dp) + (3.0 * log2sg)));
          lnratm = std::log(((nscavact * 2.0) / dp2));
          erfmas = ((lnratm / std::sqrt(2.0)) / std::log(sigmag(imode)));
          frac_m = (0.5 * ((1.0 + umerf(erfmas))));
          if ((frac_m < 0.001)) frac_m = 0.001;
          scav2m = (1.0 - frac_m);
        }
      } else {
        scav2 = 0.0;
        scav2m = 0.0;
      }
      rscav((1 + 0)) = 0.00;
      rscav((1 + 1)) = scav1;
      rscav((1 + 2)) = scav2;
      rscav((1 + 3)) = 1.00;
      rscav((1 + 4)) = 1.00;
      rscav((1 + 5)) = 1.00;
      rscav((1 + 6)) = 1.00;
      rscav((1 + 7)) = 1.00;
      rscavm((1 + 0)) = 0.00;
      rscavm((1 + 1)) = scav1m;
      rscavm((1 + 2)) = scav2m;
      rscavm((1 + 3)) = 1.00;
      rscavm((1 + 4)) = 1.00;
      rscavm((1 + 5)) = 1.00;
      rscavm((1 + 6)) = 1.00;
      rscavm((1 + 7)) = 1.00;
      if ((inucscav == 3)) {
        rscav(6) = 0.0;
        rscav(7) = 0.0;
        rscav(8) = 0.0;
        rscavm(6) = 0.0;
        rscavm(7) = 0.0;
        rscavm(8) = 0.0;
      }
      if (ukca_config.l_ukca_scale_ppe) {
        rscav(3) = (rscav(3) * glomap_config.acc_cor_scav_scaling);
        rscav(4) = (rscav(4) * glomap_config.acc_cor_scav_scaling);
        rscavm(3) = (rscavm(3) * glomap_config.acc_cor_scav_scaling);
        rscavm(4) = (rscavm(4) * glomap_config.acc_cor_scav_scaling);
      }
    }
    if ((inucscav == 2)) {
      rscav((1 + 0)) = 0.10;
      rscav((1 + 1)) = 0.25;
      rscav((1 + 2)) = 0.85;
      rscav((1 + 3)) = 0.99;
      rscav((1 + 4)) = 0.20;
      rscav((1 + 5)) = 0.40;
      rscav((1 + 6)) = 0.40;
      rscav((1 + 7)) = 0.40;
      rscavm((1 + 0)) = 0.10;
      rscavm((1 + 1)) = 0.25;
      rscavm((1 + 2)) = 0.85;
      rscavm((1 + 3)) = 0.99;
      rscavm((1 + 4)) = 0.20;
      rscavm((1 + 5)) = 0.40;
      rscavm((1 + 6)) = 0.40;
      rscavm((1 + 7)) = 0.40;
    }
    switch_ = i_none;
    if (lcvrainout) {
      throw std::runtime_error("ukca_rainout: lines 378-379 not ported (not run in the BOMEX reference)");
    }
    if ((autoconv1d(jl) > 1.0e-10)) {
      if ((switch_ == i_none)) switch_ = i_dynm;
      if ((switch_ == i_conv)) switch_ = i_both;
    }
    if ((switch_ > i_none)) {
      { const int _e6 = (*topmode);
      for (imode = 1; imode <= _e6; ++imode) {
        if (mode(imode)) {
          if ((nd(jl, imode) > num_eps(imode))) {
            if ((((modesol(imode) == 1)) || ((t(jl) < tice)))) {
              if (((switch_ == i_conv) || (switch_ == i_both))) {
                throw std::runtime_error("ukca_rainout: lines 404-409 not ported (not run in the BOMEX reference)");
              }
              if ((switch_ == i_both)) deln0_conv = deln0;
              if ((((switch_ == i_dynm)) || ((switch_ == i_both)))) {
                if ((clwc(jl) < 1.0e-10)) {
                  deln0 = ((clf(jl) * nd(jl, imode)) * ((1.0 - std::exp((-(dtc / tau_conv_dyn))))));
                } else {
                  beta = (autoconv1d(jl) / clwc(jl));
                  deln0 = (((rain_frac * clf(jl)) * nd(jl, imode)) * ((1.0 - std::exp((-(dtc * beta))))));
                }
              }
              if ((switch_ == i_both)) {
                throw std::runtime_error("ukca_rainout: lines 441-446 not ported (not run in the BOMEX reference)");
              }
              deln = (deln0 * rscav(imode));
              { const int _e7 = (*ncp);
              for (icp = 1; icp <= _e7; ++icp) {
                if (component(imode, icp)) {
                  dm(icp) = ((deln0 * md(jl, imode, icp)) * rscavm(imode));
                }
              } }
              ndnew = (nd(jl, imode) - deln);
              if ((ndnew > num_eps(imode))) {
                mdt(jl, imode) = 0.0;
                { const int _e8 = (*ncp);
                for (icp = 1; icp <= _e8; ++icp) {
                  if (component(imode, icp)) {
                    md(jl, imode, icp) = ((((nd(jl, imode) * md(jl, imode, icp)) - dm(icp))) / ndnew);
                    mdt(jl, imode) = (mdt(jl, imode) + md(jl, imode, icp));
                  } else {
                    md(jl, imode, icp) = 0.0;
                  }
                } }
                nd(jl, imode) = ndnew;
                { const int _e9 = (*ncp);
                for (icp = 1; icp <= _e9; ++icp) {
                  if (component(imode, icp)) {
                    if ((icp == cp_su)) {
                      if ((((imode == mode_nuc_sol)) && ((nmasnuscsunucsol > 0)))) bud_aer_mas(jl, nmasnuscsunucsol) = (bud_aer_mas(jl, nmasnuscsunucsol) + dm(icp));
                      if ((((imode == mode_ait_sol)) && ((nmasnuscsuaitsol > 0)))) bud_aer_mas(jl, nmasnuscsuaitsol) = (bud_aer_mas(jl, nmasnuscsuaitsol) + dm(icp));
                      if ((((imode == mode_acc_sol)) && ((nmasnuscsuaccsol > 0)))) bud_aer_mas(jl, nmasnuscsuaccsol) = (bud_aer_mas(jl, nmasnuscsuaccsol) + dm(icp));
                      if ((((imode == mode_cor_sol)) && ((nmasnuscsucorsol > 0)))) bud_aer_mas(jl, nmasnuscsucorsol) = (bud_aer_mas(jl, nmasnuscsucorsol) + dm(icp));
                    }
                    if ((icp == cp_bc)) {
                      if ((((imode == mode_ait_sol)) && ((nmasnuscbcaitsol > 0)))) bud_aer_mas(jl, nmasnuscbcaitsol) = (bud_aer_mas(jl, nmasnuscbcaitsol) + dm(icp));
                      if ((((imode == mode_acc_sol)) && ((nmasnuscbcaccsol > 0)))) bud_aer_mas(jl, nmasnuscbcaccsol) = (bud_aer_mas(jl, nmasnuscbcaccsol) + dm(icp));
                      if ((((imode == mode_cor_sol)) && ((nmasnuscbccorsol > 0)))) bud_aer_mas(jl, nmasnuscbccorsol) = (bud_aer_mas(jl, nmasnuscbccorsol) + dm(icp));
                      if ((((imode == mode_ait_insol)) && ((nmasnuscbcaitins > 0)))) bud_aer_mas(jl, nmasnuscbcaitins) = (bud_aer_mas(jl, nmasnuscbcaitins) + dm(icp));
                    }
                    if ((icp == cp_oc)) {
                      if ((((imode == mode_nuc_sol)) && ((nmasnuscocnucsol > 0)))) bud_aer_mas(jl, nmasnuscocnucsol) = (bud_aer_mas(jl, nmasnuscocnucsol) + dm(icp));
                      if ((((imode == mode_ait_sol)) && ((nmasnuscocaitsol > 0)))) bud_aer_mas(jl, nmasnuscocaitsol) = (bud_aer_mas(jl, nmasnuscocaitsol) + dm(icp));
                      if ((((imode == mode_acc_sol)) && ((nmasnuscocaccsol > 0)))) bud_aer_mas(jl, nmasnuscocaccsol) = (bud_aer_mas(jl, nmasnuscocaccsol) + dm(icp));
                      if ((((imode == mode_cor_sol)) && ((nmasnuscoccorsol > 0)))) bud_aer_mas(jl, nmasnuscoccorsol) = (bud_aer_mas(jl, nmasnuscoccorsol) + dm(icp));
                      if ((((imode == mode_ait_insol)) && ((nmasnuscocaitins > 0)))) bud_aer_mas(jl, nmasnuscocaitins) = (bud_aer_mas(jl, nmasnuscocaitins) + dm(icp));
                    }
                    if ((icp == cp_cl)) {
                      if ((((imode == mode_acc_sol)) && ((nmasnuscssaccsol > 0)))) bud_aer_mas(jl, nmasnuscssaccsol) = (bud_aer_mas(jl, nmasnuscssaccsol) + dm(icp));
                      if ((((imode == mode_cor_sol)) && ((nmasnuscsscorsol > 0)))) bud_aer_mas(jl, nmasnuscsscorsol) = (bud_aer_mas(jl, nmasnuscsscorsol) + dm(icp));
                    }
                    if ((icp == cp_so)) {
                      throw std::runtime_error("ukca_rainout: lines 549-560 not ported (not run in the BOMEX reference)");
                    }
                    if ((icp == cp_du)) {
                      if ((((imode == mode_acc_sol)) && ((nmasnuscduaccsol > 0)))) bud_aer_mas(jl, nmasnuscduaccsol) = (bud_aer_mas(jl, nmasnuscduaccsol) + dm(icp));
                      if ((((imode == mode_cor_sol)) && ((nmasnuscducorsol > 0)))) bud_aer_mas(jl, nmasnuscducorsol) = (bud_aer_mas(jl, nmasnuscducorsol) + dm(icp));
                      if ((((imode == mode_acc_insol)) && ((nmasnuscduaccins > 0)))) bud_aer_mas(jl, nmasnuscduaccins) = (bud_aer_mas(jl, nmasnuscduaccins) + dm(icp));
                      if ((((imode == mode_cor_insol)) && ((nmasnuscducorins > 0)))) bud_aer_mas(jl, nmasnuscducorins) = (bud_aer_mas(jl, nmasnuscducorins) + dm(icp));
                      if ((((imode == mode_sup_insol)) && ((nmasnuscdusupins > 0)))) bud_aer_mas(jl, nmasnuscdusupins) = (bud_aer_mas(jl, nmasnuscdusupins) + dm(icp));
                    }
                    if ((icp == cp_no3)) {
                      throw std::runtime_error("ukca_rainout: lines 580-588 not ported (not run in the BOMEX reference)");
                    }
                    if ((icp == cp_nh4)) {
                      throw std::runtime_error("ukca_rainout: lines 591-599 not ported (not run in the BOMEX reference)");
                    }
                    if ((icp == cp_nn)) {
                      throw std::runtime_error("ukca_rainout: lines 602-607 not ported (not run in the BOMEX reference)");
                    }
                    if ((icp == cp_mp)) {
                      throw std::runtime_error("ukca_rainout: lines 610-630 not ported (not run in the BOMEX reference)");
                    }
                  }
                } }
              }
            }
          }
        }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
