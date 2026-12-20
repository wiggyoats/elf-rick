// ukca_cloudproc (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_cloudproc.hpp"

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

// ukca_cloudproc (ukca_cloudproc.f90 lines 46-313)
void ukca_cloudproc(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, double* lowcloud_p, double* vfac_p, double act, int iactmethod, double* bud_aer_mas_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_mp;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_setup_indices::nmasprocsuintr23;
  using ukca_setup_indices::nmasprocbcintr23;
  using ukca_setup_indices::nmasprococintr23;
  using ukca_setup_indices::nmasprocsointr23;
  using ukca_setup_indices::nmasprocntintr23;
  using ukca_setup_indices::nmasprocnhintr23;
  using ukca_setup_indices::nmasprocmpintr23;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V1<double> lowcloud{lowcloud_p, 1};
  V1<double> vfac{vfac_p, 1};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CLOUDPROC";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] double f = uninit_value<double>();
  [[maybe_unused]] double dp = uninit_value<double>();
  [[maybe_unused]] double lnratn = uninit_value<double>();
  [[maybe_unused]] double erfnum = uninit_value<double>();
  [[maybe_unused]] double frac_n = uninit_value<double>();
  [[maybe_unused]] double deln = uninit_value<double>();
  [[maybe_unused]] double log2sg = uninit_value<double>();
  [[maybe_unused]] double dp2 = uninit_value<double>();
  [[maybe_unused]] double lnratm = uninit_value<double>();
  [[maybe_unused]] double erfmas = uninit_value<double>();
  [[maybe_unused]] double frac_m = uninit_value<double>();
  [[maybe_unused]] A1<double> dm(1, glomap_variables.ncp);
  [[maybe_unused]] double newn = uninit_value<double>();
  [[maybe_unused]] double newnp1 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mfrac_0 = glomap_variables.mfrac_0.view();
  mmid = glomap_variables.mmid.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  sigmag = glomap_variables.sigmag.view();
  if ((iactmethod == 1)) {
    { const int _e1 = nbox;
    for (jl = 1; jl <= _e1; ++jl) {
      f = (lowcloud(jl) * vfac(jl));
      if ((f > 0.0)) {
        dp = drydp(jl, mode_ait_sol);
        if ((nd(jl, mode_ait_sol) > num_eps(mode_ait_sol))) {
          lnratn = std::log(((act * 2.0) / dp));
          erfnum = ((lnratn / std::sqrt(2.0)) / std::log(sigmag(mode_ait_sol)));
          frac_n = (0.5 * ((1.0 + umerf(erfnum))));
          if ((frac_n < 0.5)) frac_n = 0.5;
          if ((frac_n < 0.99)) {
            deln = (nd(jl, mode_ait_sol) * ((1.0 - frac_n)));
            deln = (deln * f);
            log2sg = (std::log(sigmag(mode_ait_sol)) * std::log(sigmag(mode_ait_sol)));
            dp2 = std::exp((std::log(dp) + (3.0 * log2sg)));
            lnratm = std::log(((act * 2.0) / dp2));
            erfmas = ((lnratm / std::sqrt(2.0)) / std::log(sigmag(mode_ait_sol)));
            frac_m = (0.5 * ((1.0 + umerf(erfmas))));
            newn = (nd(jl, mode_ait_sol) - deln);
            newnp1 = (nd(jl, mode_acc_sol) + deln);
            if ((newn > num_eps(mode_ait_sol))) {
              { const int _e2 = (*ncp);
              for (icp = 1; icp <= _e2; ++icp) {
                if (component(mode_ait_sol, icp)) {
                  dm(icp) = ((md(jl, mode_ait_sol, icp) * nd(jl, mode_ait_sol)) * ((1.0 - frac_m)));
                  dm(icp) = (dm(icp) * f);
                } else {
                  dm(icp) = 0.0;
                }
                if ((((icp == cp_su)) && ((nmasprocsuintr23 > 0)))) bud_aer_mas(jl, nmasprocsuintr23) = (bud_aer_mas(jl, nmasprocsuintr23) + dm(icp));
                if ((((icp == cp_bc)) && ((nmasprocbcintr23 > 0)))) bud_aer_mas(jl, nmasprocbcintr23) = (bud_aer_mas(jl, nmasprocbcintr23) + dm(icp));
                if ((((icp == cp_oc)) && ((nmasprococintr23 > 0)))) bud_aer_mas(jl, nmasprococintr23) = (bud_aer_mas(jl, nmasprococintr23) + dm(icp));
                if ((((icp == cp_so)) && ((nmasprocsointr23 > 0)))) bud_aer_mas(jl, nmasprocsointr23) = (bud_aer_mas(jl, nmasprocsointr23) + dm(icp));
                if ((((icp == cp_no3)) && ((nmasprocntintr23 > 0)))) bud_aer_mas(jl, nmasprocntintr23) = (bud_aer_mas(jl, nmasprocntintr23) + dm(icp));
                if ((((icp == cp_nh4)) && ((nmasprocnhintr23 > 0)))) bud_aer_mas(jl, nmasprocnhintr23) = (bud_aer_mas(jl, nmasprocnhintr23) + dm(icp));
                if ((((icp == cp_mp)) && ((nmasprocmpintr23 > 0)))) bud_aer_mas(jl, nmasprocmpintr23) = (bud_aer_mas(jl, nmasprocmpintr23) + dm(icp));
              } }
              mdt(jl, mode_ait_sol) = 0.0;
              { const int _e3 = (*ncp);
              for (icp = 1; icp <= _e3; ++icp) {
                if (component(mode_ait_sol, icp)) {
                  md(jl, mode_ait_sol, icp) = ((((nd(jl, mode_ait_sol) * md(jl, mode_ait_sol, icp)) - dm(icp))) / newn);
                  mdt(jl, mode_ait_sol) = (mdt(jl, mode_ait_sol) + md(jl, mode_ait_sol, icp));
                } else {
                  md(jl, mode_ait_sol, icp) = 0.0;
                }
              } }
              nd(jl, mode_ait_sol) = newn;
              mdt(jl, mode_acc_sol) = 0.0;
              { const int _e4 = (*ncp);
              for (icp = 1; icp <= _e4; ++icp) {
                if (component(mode_acc_sol, icp)) {
                  md(jl, mode_acc_sol, icp) = ((((nd(jl, mode_acc_sol) * md(jl, mode_acc_sol, icp)) + dm(icp))) / newnp1);
                  mdt(jl, mode_acc_sol) = (mdt(jl, mode_acc_sol) + md(jl, mode_acc_sol, icp));
                } else {
                  md(jl, mode_acc_sol, icp) = 0.0;
                }
              } }
              nd(jl, mode_acc_sol) = newnp1;
            }
          }
        } else {
          { const int _e5 = (*ncp);
          for (icp = 1; icp <= _e5; ++icp) {
            if (component(mode_ait_sol, icp)) {
              md(jl, mode_ait_sol, icp) = (mmid(mode_ait_sol) * mfrac_0(mode_ait_sol, icp));
            }
          } }
          mdt(jl, mode_ait_sol) = mmid(mode_ait_sol);
        }
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
