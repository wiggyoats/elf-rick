// calc_3d_cca-cal3dcca (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "physics/um/calc_3d_cca-cal3dcca.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/fortran.hpp"
#include "physics/um/farray.hpp"
#include "physics/um/f2c_rt.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/um/modules/cv_param_mod.hpp"
#include "physics/um/modules/cv_run_mod.hpp"

namespace lfric::physics {

// calc_3d_cca (calc_3d_cca-cal3dcca.f90 lines 31-376)
void calc_3d_cca(int np_field, int npnts, int nlev, int n_cca_lev, int nbl, int* cld_base_p, int* cld_top_p, double* p_lyr_bnds_p, int* frz_lev_p, double* cca_2d_p, double* cca_3d_p, double* z_theta_p, double* z_rho_p) {
  using cv_param_mod::deep_dp;
  using cv_run_mod::l_cloud_deep;
  using cv_run_mod::l_ccrad;
  V1<int> cld_base{cld_base_p, 1};
  V1<int> cld_top{cld_top_p, 1};
  V2<double> p_lyr_bnds{p_lyr_bnds_p, 1, (np_field), 0};
  V1<int> frz_lev{frz_lev_p, 1};
  V1<double> cca_2d{cca_2d_p, 1};
  V2<double> cca_3d{cca_3d_p, 1, (np_field), 1};
  V2<double> z_theta{z_theta_p, 1, (np_field), 1};
  V2<double> z_rho{z_rho_p, 1, (np_field), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "CALC_3D_CCA";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int anv_lev = uninit_value<int>();
  [[maybe_unused]] double anv_dep = uninit_value<double>();
  [[maybe_unused]] double anv_p_dep = uninit_value<double>();
  [[maybe_unused]] double anv_z_dep = uninit_value<double>();
  [[maybe_unused]] double anv_p_base = uninit_value<double>();
  [[maybe_unused]] double p_cld_base = uninit_value<double>();
  [[maybe_unused]] double p_cld_top = uninit_value<double>();
  [[maybe_unused]] A1<lg> cbct_crit(1, npnts);
  [[maybe_unused]] A1<lg> dep_crit(1, npnts);
  [[maybe_unused]] A1<lg> base_crit(1, npnts);
  [[maybe_unused]] A1<lg> anv_on(1, npnts);
  [[maybe_unused]] A1<int> tp_of_lp(1, npnts);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = npnts;
  for (i = 1; i <= _e1; ++i) {
    cbct_crit(i) = false;
    dep_crit(i) = false;
    base_crit(i) = false;
    anv_on(i) = false;
    tp_of_lp(i) = 0;
  } }
  if (l_ccrad) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      cbct_crit(i) = (((((cld_top(i) >= cld_base(i))) && ((cld_top(i) != 0))) && ((cld_base(i) != 0))));
      base_crit(i) = ((((cld_base(i) < frz_lev(i))) && ((cld_top(i) > frz_lev(i)))));
      tp_of_lp(i) = cld_top(i);
    } }
  } else {
    throw std::runtime_error("calc_3d_cca: lines 190-195 not ported (not run in the BOMEX reference)");
  }
  if (l_cloud_deep) {
    { const int _e3 = npnts;
    for (i = 1; i <= _e3; ++i) {
      p_cld_base = p_lyr_bnds(i, std::max<int>((cld_base(i) - 1), 0));
      p_cld_top = p_lyr_bnds(i, cld_top(i));
      dep_crit(i) = (((p_cld_base - p_cld_top)) >= deep_dp);
    } }
  } else {
    throw std::runtime_error("calc_3d_cca: lines 208-210 not ported (not run in the BOMEX reference)");
  }
  { const int _e4 = npnts;
  for (i = 1; i <= _e4; ++i) {
    if ((base_crit(i) && dep_crit(i))) {
      anv_on(i) = true;
    }
  } }
  { const int _e5 = npnts;
  for (i = 1; i <= _e5; ++i) {
    if ((cbct_crit(i) && ((cca_2d(i) > 0.0)))) {
      if (anv_on(i)) {
        throw std::runtime_error("calc_3d_cca: lines 237-338 not ported (not run in the BOMEX reference)");
      } else {
        { const int _e6 = tp_of_lp(i);
        for (k = cld_base(i); k <= _e6; ++k) {
          cca_3d(i, k) = cca_2d(i);
        } }
      }
      if ((!l_ccrad)) {
        throw std::runtime_error("calc_3d_cca: lines 354-362 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  return;
}

}  // namespace lfric::physics
