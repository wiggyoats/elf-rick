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

namespace lfric::physics::uk {

// ukca_rainout (ukca_rainout.f90 lines 47-652)
void ukca_rainout(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* fconv_conv_p, double* crain_p, double* crain_up_p, double* clwc_p, double* clf_p, double* autoconv1d_p, double* t_p, double dtc, double* bud_aer_mas_p, int inucscav, lg lcvrainout, double* wetdp_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_config_specification_mod::glomap_config;
  using ukca_config_specification_mod::ukca_config;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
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
        throw std::runtime_error("ukca_rainout: lines 288-307 not ported (not run in the BOMEX reference)");
      } else {
        scav1 = 0.0;
        scav1m = 0.0;
      }
      imode = mode_acc_sol;
      dp = wetdp(jl, imode);
      if ((nd(jl, imode) > num_eps(imode))) {
        throw std::runtime_error("ukca_rainout: lines 319-340 not ported (not run in the BOMEX reference)");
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
          throw std::runtime_error("ukca_rainout: lines 391-642 not ported (not run in the BOMEX reference)");
        }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
