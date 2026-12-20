// cloud_w_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/cloud_w_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/con_rad_mod-6a.hpp"

namespace lfric::physics {

// cloud_w_6a (cloud_w_mod-6a.f90 lines 48-317)
void cloud_w_6a(int k, int npnts, int* start_lev_p, double* flxkp1_p, double* qclpk_p, double* qcfpk_p, double* qsekp1_p, double* delpkp1_p, lg* bwkp1_p, lg* bland_p, lg* bterm_p, lg l_q_interact, int* lcbase_p, int* lctop_p, double* qclpkp1_p, double* qcfpkp1_p, double* tcw_p, double* depth_p, double* cclwp_p, double* lcca_p, int* iccb_p, int* icct_p, double* prekp1_p, double* cca_p, double* ccwkp1_p, int* idx_p, int ni) {
  using planet_constants_mod::g;
  using cv_run_mod::mparwtr;
  using cv_run_mod::qlmin;
  using cv_run_mod::fac_qsat;
  using cv_run_mod::ccw_for_precip_opt;
  V1<int> start_lev{start_lev_p, 1};
  V1<double> flxkp1{flxkp1_p, 1};
  V1<double> qclpk{qclpk_p, 1};
  V1<double> qcfpk{qcfpk_p, 1};
  V1<double> qsekp1{qsekp1_p, 1};
  V1<double> delpkp1{delpkp1_p, 1};
  V1<lg> bwkp1{bwkp1_p, 1};
  V1<lg> bland{bland_p, 1};
  V1<lg> bterm{bterm_p, 1};
  V1<int> lcbase{lcbase_p, 1};
  V1<int> lctop{lctop_p, 1};
  V1<double> qclpkp1{qclpkp1_p, 1};
  V1<double> qcfpkp1{qcfpkp1_p, 1};
  V1<double> tcw{tcw_p, 1};
  V1<double> depth{depth_p, 1};
  V1<double> cclwp{cclwp_p, 1};
  V1<double> lcca{lcca_p, 1};
  V1<int> iccb{iccb_p, 1};
  V1<int> icct{icct_p, 1};
  V1<double> prekp1{prekp1_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> ccwkp1{ccwkp1_p, 1};
  V1<int> idx{idx_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CLOUD_W_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] double mparmult = uninit_value<double>();
  [[maybe_unused]] A1<double> tmp_ccwkp1(1, npnts);
  [[maybe_unused]] A1<double> ccwk(1, npnts);
  [[maybe_unused]] A1<double> xmin(1, npnts);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ni;
  for (m = 1; m <= _e1; ++m) {
    i = idx(m);
    tmp_ccwkp1(i) = (qclpkp1(i) + qcfpkp1(i));
    ccwk(i) = (qclpk(i) + qcfpk(i));
    prekp1(i) = 0.0;
  } }
  { const auto _c2 = ccw_for_precip_opt;
  if (_c2 == 4) {
    { const int _e3 = ni;
    for (m = 1; m <= _e3; ++m) {
      i = idx(m);
      xmin(i) = fmax2(fmin2(mparwtr, (fac_qsat * qsekp1(i))), qlmin);
    } }
  }
  else if (_c2 == 3) {
    throw std::runtime_error("cloud_w_6a: lines 208-230 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == 2) {
    throw std::runtime_error("cloud_w_6a: lines 234-254 not ported (not run in the BOMEX reference)");
  }
  else if (_c2 == 1) {
    { const int _e4 = ni;
    for (m = 1; m <= _e4; ++m) {
      throw std::runtime_error("cloud_w_6a: lines 260-269 not ported (not run in the BOMEX reference)");
    } }
  }
  }
  { const int _e5 = ni;
  for (m = 1; m <= _e5; ++m) {
    i = idx(m);
    if (bwkp1(i)) {
      if ((qclpkp1(i) > xmin(i))) {
        prekp1(i) = ((((qclpkp1(i) - xmin(i))) * flxkp1(i)) / g);
        qclpkp1(i) = xmin(i);
      }
    } else {
      if ((qcfpkp1(i) > xmin(i))) {
        prekp1(i) = ((((qcfpkp1(i) - xmin(i))) * flxkp1(i)) / g);
        qcfpkp1(i) = xmin(i);
      }
    }
    ccwkp1(i) = fmax2((qclpkp1(i) + qcfpkp1(i)), 0.0);
  } }
  con_rad_6a(k, npnts, ptr(start_lev), ptr(ccwk), ptr(ccwkp1), ptr(tmp_ccwkp1), ptr(flxkp1), ptr(delpkp1), l_q_interact, ptr(bterm), ptr(tcw), ptr(cclwp), ptr(lcca), ptr(lcbase), ptr(lctop), ptr(iccb), ptr(icct), ptr(cca), ptr(idx), ni);
  return;
}

}  // namespace lfric::physics
