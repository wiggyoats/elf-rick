// ukca_remode (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_remode.hpp"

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

// ukca_remode (ukca_remode.f90 lines 49-418)
void ukca_remode(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, int imerge, double* bud_aer_mas_p, int* n_merge_1d_p, double* pmid_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::cp_su;
  using ukca_mode_setup::cp_bc;
  using ukca_mode_setup::cp_oc;
  using ukca_mode_setup::cp_so;
  using ukca_mode_setup::cp_no3;
  using ukca_mode_setup::cp_nh4;
  using ukca_mode_setup::cp_mp;
  using ukca_mode_setup::cp_cl;
  using ukca_mode_setup::cp_nn;
  using ukca_setup_indices::nmasmergsuintr12;
  using ukca_setup_indices::nmasmergocintr12;
  using ukca_setup_indices::nmasmergsointr12;
  using ukca_setup_indices::nmasmergsuintr34;
  using ukca_setup_indices::nmasmergbcintr34;
  using ukca_setup_indices::nmasmergocintr34;
  using ukca_setup_indices::nmasmergssintr34;
  using ukca_setup_indices::nmasmergsointr34;
  using ukca_setup_indices::nmasmergntintr34;
  using ukca_setup_indices::nmasmergnhintr34;
  using ukca_setup_indices::nmasmergnnintr34;
  using ukca_setup_indices::nmasmergmpintr34;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_ait_sol;
  using ukca_mode_setup::mode_acc_sol;
  using ukca_setup_indices::nmasmergbcintr23;
  using ukca_setup_indices::nmasmergocintr23;
  using ukca_setup_indices::nmasmergsointr23;
  using ukca_setup_indices::nmasmergsuintr23;
  using ukca_setup_indices::nmasmergntintr23;
  using ukca_setup_indices::nmasmergnhintr23;
  using ukca_setup_indices::nmasmergmpintr23;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V2<double> bud_aer_mas{bud_aer_mas_p, 1, (nbox), 0, (nbudaer) - (0) + 1};
  V2<int> n_merge_1d{n_merge_1d_p, 1, (nbox), 1, (nmodes)};
  V1<double> pmid{pmid_p, 1};
  const int one_kind_intthirtytwo = 1;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_REMODE";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> ddplim0;
  [[maybe_unused]] V1<double> ddpmid;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> sigmag;
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] double dp = uninit_value<double>();
  [[maybe_unused]] double dp_ip1 = uninit_value<double>();
  [[maybe_unused]] double dp_thresh1 = uninit_value<double>();
  [[maybe_unused]] double dp_thresh2 = uninit_value<double>();
  [[maybe_unused]] double lnratn = uninit_value<double>();
  [[maybe_unused]] double erfnum = uninit_value<double>();
  [[maybe_unused]] double frac_n = uninit_value<double>();
  [[maybe_unused]] double deln = uninit_value<double>();
  [[maybe_unused]] double log2sg = uninit_value<double>();
  [[maybe_unused]] double lnratm = uninit_value<double>();
  [[maybe_unused]] double erfmas = uninit_value<double>();
  [[maybe_unused]] double frac_m = uninit_value<double>();
  [[maybe_unused]] A1<double> dm(1, glomap_variables.ncp);
  [[maybe_unused]] double dp2 = uninit_value<double>();
  [[maybe_unused]] double newn = uninit_value<double>();
  [[maybe_unused]] double newnp1 = uninit_value<double>();
  [[maybe_unused]] A1<int> nmodemax_merge(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  ddplim0 = glomap_variables.ddplim0.view();
  ddpmid = glomap_variables.ddpmid.view();
  mfrac_0 = glomap_variables.mfrac_0.view();
  mmid = glomap_variables.mmid.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  num_eps = glomap_variables.num_eps.view();
  sigmag = glomap_variables.sigmag.view();
  for (int _i1 = 1; _i1 <= nbox; ++_i1)
    nmodemax_merge(_i1) = 3;
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    if (((pmid(_i2) < 1.0e4))) nmodemax_merge(_i2) = 2;
  { const int _e3 = nbox;
  for (jl = 1; jl <= _e3; ++jl) {
    { const int _e4 = nmodemax_merge(jl);
    for (imode = 1; imode <= _e4; ++imode) {
      if (mode(imode)) {
        dp = drydp(jl, imode);
        dp_ip1 = drydp(jl, (imode + 1));
        if ((imerge == 1)) {
          dp_thresh1 = ddpmid((imode + 1));
          dp_thresh2 = ddpmid((imode + 1));
        }
        if ((imerge == 2)) {
          dp_thresh1 = ddplim0((imode + 1));
          dp_thresh2 = ddplim0((imode + 1));
        }
        if ((imerge == 3)) {
          dp_thresh1 = std::sqrt((dp * dp_ip1));
          dp_thresh2 = std::sqrt((dp * dp_ip1));
        }
        if ((((dp > dp_thresh1)) || ((imerge == 3)))) {
          if ((nd(jl, imode) > num_eps(imode))) {
            n_merge_1d(jl, imode) = (n_merge_1d(jl, imode) + one_kind_intthirtytwo);
            lnratn = std::log((dp_thresh2 / dp));
            erfnum = ((lnratn / std::sqrt(2.0)) / std::log(sigmag(imode)));
            frac_n = (0.5 * ((1.0 + umerf(erfnum))));
            if ((frac_n < 0.5)) frac_n = 0.5;
            deln = (nd(jl, imode) * ((1.0 - frac_n)));
            log2sg = (std::log(sigmag(imode)) * std::log(sigmag(imode)));
            dp2 = std::exp((std::log(dp) + (3.0 * log2sg)));
            lnratm = std::log((dp_thresh2 / dp2));
            erfmas = ((lnratm / std::sqrt(2.0)) / std::log(sigmag(imode)));
            frac_m = (0.5 * ((1.0 + umerf(erfmas))));
            if ((frac_m < 0.001)) frac_m = 0.001;
            newn = (nd(jl, imode) - deln);
            newnp1 = (nd(jl, (imode + 1)) + deln);
            if ((newn > num_eps(imode))) {
              { const int _e5 = (*ncp);
              for (icp = 1; icp <= _e5; ++icp) {
                if (component(imode, icp)) {
                  dm(icp) = ((md(jl, imode, icp) * nd(jl, imode)) * ((1.0 - frac_m)));
                  if ((imode == mode_nuc_sol)) {
                    if ((((icp == cp_su)) && ((nmasmergsuintr12 > 0)))) bud_aer_mas(jl, nmasmergsuintr12) = (bud_aer_mas(jl, nmasmergsuintr12) + dm(icp));
                    if ((((icp == cp_oc)) && ((nmasmergocintr12 > 0)))) bud_aer_mas(jl, nmasmergocintr12) = (bud_aer_mas(jl, nmasmergocintr12) + dm(icp));
                    if ((((icp == cp_so)) && ((nmasmergsointr12 > 0)))) bud_aer_mas(jl, nmasmergsointr12) = (bud_aer_mas(jl, nmasmergsointr12) + dm(icp));
                  }
                  if ((imode == mode_ait_sol)) {
                    if ((((icp == cp_su)) && ((nmasmergsuintr23 > 0)))) bud_aer_mas(jl, nmasmergsuintr23) = (bud_aer_mas(jl, nmasmergsuintr23) + dm(icp));
                    if ((((icp == cp_bc)) && ((nmasmergbcintr23 > 0)))) bud_aer_mas(jl, nmasmergbcintr23) = (bud_aer_mas(jl, nmasmergbcintr23) + dm(icp));
                    if ((((icp == cp_oc)) && ((nmasmergocintr23 > 0)))) bud_aer_mas(jl, nmasmergocintr23) = (bud_aer_mas(jl, nmasmergocintr23) + dm(icp));
                    if ((((icp == cp_so)) && ((nmasmergsointr23 > 0)))) bud_aer_mas(jl, nmasmergsointr23) = (bud_aer_mas(jl, nmasmergsointr23) + dm(icp));
                    if ((((icp == cp_no3)) && ((nmasmergntintr23 > 0)))) bud_aer_mas(jl, nmasmergntintr23) = (bud_aer_mas(jl, nmasmergntintr23) + dm(icp));
                    if ((((icp == cp_nh4)) && ((nmasmergnhintr23 > 0)))) bud_aer_mas(jl, nmasmergnhintr23) = (bud_aer_mas(jl, nmasmergnhintr23) + dm(icp));
                    if ((((icp == cp_mp)) && ((nmasmergmpintr23 > 0)))) bud_aer_mas(jl, nmasmergmpintr23) = (bud_aer_mas(jl, nmasmergmpintr23) + dm(icp));
                  }
                  if ((imode == mode_acc_sol)) {
                    if ((((icp == cp_su)) && ((nmasmergsuintr34 > 0)))) bud_aer_mas(jl, nmasmergsuintr34) = (bud_aer_mas(jl, nmasmergsuintr34) + dm(icp));
                    if ((((icp == cp_bc)) && ((nmasmergbcintr34 > 0)))) bud_aer_mas(jl, nmasmergbcintr34) = (bud_aer_mas(jl, nmasmergbcintr34) + dm(icp));
                    if ((((icp == cp_oc)) && ((nmasmergocintr34 > 0)))) bud_aer_mas(jl, nmasmergocintr34) = (bud_aer_mas(jl, nmasmergocintr34) + dm(icp));
                    if ((((icp == cp_cl)) && ((nmasmergssintr34 > 0)))) bud_aer_mas(jl, nmasmergssintr34) = (bud_aer_mas(jl, nmasmergssintr34) + dm(icp));
                    if ((((icp == cp_so)) && ((nmasmergsointr34 > 0)))) bud_aer_mas(jl, nmasmergsointr34) = (bud_aer_mas(jl, nmasmergsointr34) + dm(icp));
                    if ((((icp == cp_no3)) && ((nmasmergntintr34 > 0)))) bud_aer_mas(jl, nmasmergntintr34) = (bud_aer_mas(jl, nmasmergntintr34) + dm(icp));
                    if ((((icp == cp_nh4)) && ((nmasmergnhintr34 > 0)))) bud_aer_mas(jl, nmasmergnhintr34) = (bud_aer_mas(jl, nmasmergnhintr34) + dm(icp));
                    if ((((icp == cp_nn)) && ((nmasmergnnintr34 > 0)))) bud_aer_mas(jl, nmasmergnnintr34) = (bud_aer_mas(jl, nmasmergnnintr34) + dm(icp));
                    if ((((icp == cp_mp)) && ((nmasmergmpintr34 > 0)))) bud_aer_mas(jl, nmasmergmpintr34) = (bud_aer_mas(jl, nmasmergmpintr34) + dm(icp));
                  }
                } else {
                  dm(icp) = 0.0;
                }
              } }
              mdt(jl, imode) = 0.0;
              { const int _e6 = (*ncp);
              for (icp = 1; icp <= _e6; ++icp) {
                if (component(imode, icp)) {
                  md(jl, imode, icp) = ((((nd(jl, imode) * md(jl, imode, icp)) - dm(icp))) / newn);
                  mdt(jl, imode) = (mdt(jl, imode) + md(jl, imode, icp));
                } else {
                  md(jl, imode, icp) = 0.0;
                }
              } }
              nd(jl, imode) = newn;
              mdt(jl, (imode + 1)) = 0.0;
              { const int _e7 = (*ncp);
              for (icp = 1; icp <= _e7; ++icp) {
                if (component((imode + 1), icp)) {
                  md(jl, (imode + 1), icp) = ((((nd(jl, (imode + 1)) * md(jl, (imode + 1), icp)) + dm(icp))) / newnp1);
                  mdt(jl, (imode + 1)) = (mdt(jl, (imode + 1)) + md(jl, (imode + 1), icp));
                } else {
                  md(jl, (imode + 1), icp) = 0.0;
                }
              } }
              nd(jl, (imode + 1)) = newnp1;
            }
          } else {
            { const int _e8 = (*ncp);
            for (icp = 1; icp <= _e8; ++icp) {
              if (component(imode, icp)) {
                md(jl, imode, icp) = (mmid(imode) * mfrac_0(imode, icp));
              }
            } }
            mdt(jl, imode) = mmid(imode);
          }
        }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
