// ukca_cdnc_jones_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_cdnc_jones_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"
#include "physics/ukca/gen/umerf_mod.hpp"

namespace lfric::physics::uk {

// ukca_cdnc_jones (ukca_cdnc_jones_mod.f90 lines 39-140)
void ukca_cdnc_jones(int nbox, double act, double* drydp_p, double* nd_p, glomap_variables_type& glomap_variables_local, double* ccn_1_p, double* cdnc_p) {
  using ukca_mode_setup::nmodes;
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V1<double> ccn_1{ccn_1_p, 1};
  V1<double> cdnc{cdnc_p, 1};
  const double cdnmin = 5.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CDNC_JONES";
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double dp0 = uninit_value<double>();
  [[maybe_unused]] double root2 = uninit_value<double>();
  [[maybe_unused]] A1<double> log_sigmag(1, nmodes);
  [[maybe_unused]] double erf_arg = uninit_value<double>();
  [[maybe_unused]] double erfterm = uninit_value<double>();
  [[maybe_unused]] A1<double> ccn_1_exp(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  log_v((*cm_tmp(nmodes)), ptr(glomap_variables_local.sigmag), ptr(log_sigmag));
  root2 = std::sqrt(2.0);
  { const int _e1 = nbox;
  for (i = 1; i <= _e1; ++i) {
    ccn_1(i) = 0.0;
  } }
  { const int _e2 = nmodes;
  for (imode = 1; imode <= _e2; ++imode) {
    if (glomap_variables_local.mode(imode)) {
      if ((glomap_variables_local.modesol(imode) == 1)) {
        dp0 = (2.0 * act);
        { const int _e3 = nbox;
        for (i = 1; i <= _e3; ++i) {
          erf_arg = (std::log((dp0 / drydp(i, imode))) / ((root2 * log_sigmag(imode))));
          erfterm = ((0.5 * nd(i, imode)) * ((1.0 - umerf(erf_arg))));
          ccn_1(i) = (ccn_1(i) - ((0.0025 * erfterm)));
        } }
      }
    }
  } }
  exp_v(nbox, ptr(ccn_1), ptr(ccn_1_exp));
  { const int _e4 = nbox;
  for (i = 1; i <= _e4; ++i) {
    cdnc(i) = (375.0 * ((1.0 - ccn_1_exp(i))));
    if ((cdnc(i) < cdnmin)) cdnc(i) = cdnmin;
  } }
  return;
}

}  // namespace lfric::physics::uk
