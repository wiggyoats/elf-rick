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

namespace lfric::physics::uk {

// ukca_remode (ukca_remode.f90 lines 49-418)
void ukca_remode(int nbox, int nbudaer, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, int imerge, double* bud_aer_mas_p, int* n_merge_1d_p, double* pmid_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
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
          throw std::runtime_error("ukca_remode: lines 247-408 not ported (not run in the BOMEX reference)");
        }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
