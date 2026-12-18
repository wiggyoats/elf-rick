// ukca_calc_drydiam (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_calc_drydiam.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// ukca_calc_drydiam (ukca_calc_drydiam.f90 lines 50-332)
void ukca_calc_drydiam(int nbox, glomap_variables_type& glomap_variables_local, double* nd_p, double* md_p, double* mdt_p, double* drydp_p, double* dvol_p) {
  using ukca_config_constants_mod::avogadro;
  using ukca_config_constants_mod::rho_so4;
  using ukca_constants::pi;
  using ukca_constants::mmsul;
  using ukca_mode_setup::nmodes;
  using ukca_mode_setup::mode_nuc_sol;
  using ukca_mode_setup::mode_acc_sol;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables_local.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  V2<double> drydp{drydp_p, 1, (nbox), 1, (nmodes)};
  V2<double> dvol{dvol_p, 1, (nbox), 1, (nmodes)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CALC_DRYDIAM";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> ddplim0;
  [[maybe_unused]] V2<double> mfrac_0;
  [[maybe_unused]] V1<double> mlo;
  [[maybe_unused]] V1<double> mm;
  [[maybe_unused]] V1<double> mmid;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] V1<double> num_eps;
  [[maybe_unused]] V1<double> rhocomp;
  [[maybe_unused]] V1<double> x_equation;
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A2<double> ddpcub(1, nbox, 1, nmodes);
  [[maybe_unused]] A1<double> sixovrpix(1, nmodes);
  [[maybe_unused]] A1<lg> mask(1, nbox);
  [[maybe_unused]] A1<double> ratio1(1, glomap_variables_local.ncp);
  [[maybe_unused]] double ratio2 = uninit_value<double>();
  [[maybe_unused]] double dp_thresh1 = uninit_value<double>();
  [[maybe_unused]] double dp = uninit_value<double>();
  [[maybe_unused]] double min_dvol = uninit_value<double>();
  [[maybe_unused]] double min_drydp = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables_local.component.view();
  ddplim0 = glomap_variables_local.ddplim0.view();
  mfrac_0 = glomap_variables_local.mfrac_0.view();
  mlo = glomap_variables_local.mlo.view();
  mm = glomap_variables_local.mm.view();
  mmid = glomap_variables_local.mmid.view();
  mode = glomap_variables_local.mode.view();
  ncp = &glomap_variables_local.ncp;
  num_eps = glomap_variables_local.num_eps.view();
  rhocomp = glomap_variables_local.rhocomp.view();
  x_equation = glomap_variables_local.x.view();
  for (int _i1 = 1; _i1 <= glomap_variables_local.ncp; ++_i1)
    ratio1(_i1) = (mm((_i1 - (1) + (mm.lb(1)))) / ((avogadro * rhocomp((_i1 - (1) + (rhocomp.lb(1)))))));
  { const int _e2 = nmodes;
  for (imode = 1; imode <= _e2; ++imode) {
    if (mode(imode)) {
      { const int _e3 = nbox;
      for (i = 1; i <= _e3; ++i) {
        mask(i) = ((nd(i, imode) > num_eps(imode)));
        if (mask(i)) {
          dvol(i, imode) = 0.0;
        } else {
          dvol(i, imode) = ((mmid(imode) * mmsul) / ((avogadro * rho_so4)));
        }
      } }
      { const int _e4 = (*ncp);
      for (icp = 1; icp <= _e4; ++icp) {
        if (component(imode, icp)) {
          { const int _e5 = nbox;
          for (i = 1; i <= _e5; ++i) {
            if (mask(i)) {
              dvol(i, imode) = (dvol(i, imode) + (ratio1(icp) * md(i, imode, icp)));
            }
          } }
        }
      } }
    } else {
      ratio2 = ((mmsul * mmid(imode)) / ((avogadro * rho_so4)));
      { const int _e6 = nbox;
      for (i = 1; i <= _e6; ++i) {
        dvol(i, imode) = ratio2;
      } }
    }
    sixovrpix(imode) = (6.0 / ((pi * x_equation(imode))));
    { const int _e7 = nbox;
    for (i = 1; i <= _e7; ++i) {
      ddpcub(i, imode) = (sixovrpix(imode) * dvol(i, imode));
    } }
  } }
  cubrt_v((nmodes * nbox), ptr(ddpcub), ptr(drydp));
  { const int _e8 = mode_acc_sol;
  for (imode = mode_nuc_sol; imode <= _e8; ++imode) {
    if (mode(imode)) {
      { const int _e9 = nbox;
      for (jl = 1; jl <= _e9; ++jl) {
        dp = drydp(jl, imode);
        dp_thresh1 = (ddplim0(imode) * 0.1);
        if ((dp < dp_thresh1)) {
          { const int _e10 = (*ncp);
          for (icp = 1; icp <= _e10; ++icp) {
            if (component(imode, icp)) {
              md(jl, imode, icp) = (mlo(imode) * mfrac_0(imode, icp));
            }
          } }
          mdt(jl, imode) = mlo(imode);
          dvol(jl, imode) = ((mlo(imode) * mmsul) / ((avogadro * rho_so4)));
          drydp(jl, imode) = frpow(((sixovrpix(imode) * dvol(jl, imode))), ((1.0 / 3.0)));
        }
      } }
    }
  } }
  { const int _e11 = nmodes;
  for (imode = 1; imode <= _e11; ++imode) {
    min_dvol = [&]() { double _sum13 = std::numeric_limits<double>::infinity(); for (int _i12 = 1; _i12 <= nbox; ++_i12)  _sum13 = fmin2(_sum13, (dvol(_i12, imode))); return _sum13; }();
    min_drydp = [&]() { double _sum15 = std::numeric_limits<double>::infinity(); for (int _i14 = 1; _i14 <= nbox; ++_i14)  _sum15 = fmin2(_sum15, (drydp(_i14, imode))); return _sum15; }();
    if ((((min_dvol <= 0.0)) || ((min_drydp <= 0.0)))) {
      throw std::runtime_error("ukca_calc_drydiam: lines 282-326 not ported (not run in the BOMEX reference)");
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
