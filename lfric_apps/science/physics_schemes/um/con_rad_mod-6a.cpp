// con_rad_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/con_rad_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

// con_rad_6a (con_rad_mod-6a.f90 lines 46-296)
void con_rad_6a(int k, int npnts, int* start_lev_p, double* ccwk_p, double* ccwkp1_p, double* tmp_ccwkp1_p, double* flxkp1_p, double* delpkp1_p, lg l_q_interact, lg* bterm_p, double* tcw_p, double* cclwp_p, double* lcca_p, int* lcbase_p, int* lctop_p, int* iccb_p, int* icct_p, double* cca_p, int* idx_p, int ni) {
  using science_fixes_mod::l_fix_ccb_cct;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  using planet_constants_mod::g;
  V1<int> start_lev{start_lev_p, 1};
  V1<double> ccwk{ccwk_p, 1};
  V1<double> ccwkp1{ccwkp1_p, 1};
  V1<double> tmp_ccwkp1{tmp_ccwkp1_p, 1};
  V1<double> flxkp1{flxkp1_p, 1};
  V1<double> delpkp1{delpkp1_p, 1};
  V1<lg> bterm{bterm_p, 1};
  V1<double> tcw{tcw_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V1<double> lcca{lcca_p, 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> cca{cca_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CON_RAD_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] int errorc = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_fix_ccb_cct) {
    { const int _e1 = ni;
    for (m = 1; m <= _e1; ++m) {
      i = idx(m);
      if ((k == start_lev(i))) {
        iccb(i) = k;
        cclwp(i) = 0.0;
        tcw(i) = 0.0;
        if ((lcbase(i) == 0)) lcbase(i) = iccb(i);
      }
      if (bterm(i)) {
        icct(i) = (k + 1);
        if ((lctop(i) == 0)) lctop(i) = icct(i);
      }
    } }
  } else {
    throw std::runtime_error("con_rad_6a: lines 173-217 not ported (not run in the BOMEX reference)");
  }
  if (((printstatus == prstatus_diag) || ((!l_fix_ccb_cct)))) {
    throw std::runtime_error("con_rad_6a: lines 224-245 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = ni;
  for (m = 1; m <= _e2; ++m) {
    i = idx(m);
    if ((flxkp1(i) > 0.0)) {
      tcw(i) = (tcw(i) + ((flxkp1(i) * tmp_ccwkp1(i)) / g));
      cclwp(i) = (cclwp(i) + ((ccwkp1(i) * delpkp1(i)) / g));
    }
    if ((bterm(i) && (tcw(i) > 0.0))) {
      if ((tcw(i) < 2.002e-6)) tcw(i) = 2.002e-6;
      cca(i) = (0.7873 + (0.06 * std::log(tcw(i))));
      if ((cca(i) > 1.0)) cca(i) = 1.0;
      if ((lcca(i) <= 0.0)) {
        lcca(i) = (0.7873 + (0.06 * std::log(tcw(i))));
        if ((lcca(i) > 1.0)) lcca(i) = 1.0;
      }
      tcw(i) = 0.0;
    }
  } }
  return;
}

}  // namespace lfric::physics
