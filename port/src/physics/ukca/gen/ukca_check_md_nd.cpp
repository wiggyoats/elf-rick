// ukca_check_md_nd (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_check_md_nd.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/um/modules/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_check_md_nd (ukca_check_md_nd.f90 lines 48-210)
void ukca_check_md_nd(int nbox, std::string process, double* nd_p, double* md_p, double* mdt_p) {
  using ukca_config_specification_mod::glomap_variables;
  using ukca_mode_setup::nmodes;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_oper;
  V2<double> nd{nd_p, 1, (nbox), 1, (nmodes)};
  V3<double> md{md_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> mdt{mdt_p, 1, (nbox), 1, (nmodes)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHECK_MD_ND";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<double> mlo;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] int toterr = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] A1<lg> mask1(1, nbox);
  [[maybe_unused]] A1<lg> mask2(1, nbox);
  [[maybe_unused]] A1<lg> mask12(1, nbox);
  [[maybe_unused]] A1<lg> mask3(1, nbox);
  [[maybe_unused]] A1<lg> mask4(1, nbox);
  [[maybe_unused]] A1<lg> mask5(1, nbox);
  [[maybe_unused]] A2<double> summd(1, nbox, 1, nmodes);
  [[maybe_unused]] double mdtmin = uninit_value<double>();
  [[maybe_unused]] double mdtmax = uninit_value<double>();
  [[maybe_unused]] double ndmax = uninit_value<double>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  component = glomap_variables.component.view();
  mlo = glomap_variables.mlo.view();
  mode = glomap_variables.mode.view();
  ncp = &glomap_variables.ncp;
  for (int _i2 = 1; _i2 <= nmodes; ++_i2)
    for (int _i1 = 1; _i1 <= nbox; ++_i1)
      summd(_i1, _i2) = 0.0;
  { const int _e3 = nmodes;
  for (imode = 1; imode <= _e3; ++imode) {
    if (mode(imode)) {
      { const int _e4 = (*ncp);
      for (icp = 1; icp <= _e4; ++icp) {
        if (component(imode, icp)) {
          for (int _i5 = 1; _i5 <= nbox; ++_i5)
            summd(_i5, imode) = (summd(_i5, imode) + md(_i5, imode, icp));
        }
      } }
    }
  } }
  toterr = 0;
  mdtmax = 1.0e20;
  ndmax = 1.0e9;
  { const int _e6 = nmodes;
  for (imode = 1; imode <= _e6; ++imode) {
    if (mode(imode)) {
      mdtmin = (mlo(imode) * 0.001);
      for (int _i7 = 1; _i7 <= nbox; ++_i7)
        mask1(_i7) = ((((nd(_i7, imode) < ndmax)) && ((nd(_i7, imode) >= 0.0e0))));
      for (int _i8 = 1; _i8 <= nbox; ++_i8)
        mask2(_i8) = ((((mdt(_i8, imode) < mdtmax)) && ((mdt(_i8, imode) >= (mdtmin * 0.001)))));
      for (int _i9 = 1; _i9 <= nbox; ++_i9)
        mask12(_i9) = ((((!mask1(_i9))) || ((!mask2(_i9)))));
      for (int _i10 = 1; _i10 <= nbox; ++_i10)
        mask4(_i10) = ((summd(_i10, imode) <= (mdtmin * 0.001)));
      { const int _e11 = (*ncp);
      for (icp = 1; icp <= _e11; ++icp) {
        if (component(imode, icp)) {
          for (int _i12 = 1; _i12 <= nbox; ++_i12)
            mask3(_i12) = ((((md(_i12, imode, icp) < mdtmax)) && ((md(_i12, imode, icp) >= 0.0))));
          for (int _i13 = 1; _i13 <= nbox; ++_i13)
            mask5(_i13) = ((((mask12(_i13) || ((!mask3(_i13))))) || mask4(_i13)));
          { const int _e14 = nbox;
          for (jl = 1; jl <= _e14; ++jl) {
            if (mask5(jl)) {
              if ((printstatus >= prstatus_oper))
                throw std::runtime_error("ukca_check_md_nd: lines 181-186 (the printout) not ported");
              toterr = (toterr + 1);
            }
          } }
        }
      } }
    }
  } }
  if ((toterr > 0)) {
    // (only reported, and the run stopped, with the print status at operational level or above)
    if ((printstatus >= prstatus_oper))
      throw std::runtime_error("ukca_check_md_nd: lines 199-205 not ported");
  }
  return;
}

}  // namespace lfric::physics::uk
