// glomap_clim_calc_rh_frac_clear_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/glomap_clim_calc_rh_frac_clear_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/gen/lsp_subgrid.hpp"

namespace lfric::physics::uk {

// glomap_clim_calc_rh_frac_clear (glomap_clim_calc_rh_frac_clear_mod.f90 lines 44-152)
void glomap_clim_calc_rh_frac_clear(int n_points, double* q_1d_p, double* qcf_1d_p, double* cloud_liq_frac_1d_p, double* cloud_blk_frac_1d_p, double* t_theta_levels_1d_p, double* p_theta_levels_1d_p, double* rhcrit_1d_p, double* rh_clr_1d_p) {
  V1<double> q_1d{q_1d_p, 1};
  V1<double> qcf_1d{qcf_1d_p, 1};
  V1<double> cloud_liq_frac_1d{cloud_liq_frac_1d_p, 1};
  V1<double> cloud_blk_frac_1d{cloud_blk_frac_1d_p, 1};
  V1<double> t_theta_levels_1d{t_theta_levels_1d_p, 1};
  V1<double> p_theta_levels_1d{p_theta_levels_1d_p, 1};
  V1<double> rhcrit_1d{rhcrit_1d_p, 1};
  V1<double> rh_clr_1d{rh_clr_1d_p, 1};
  const double less_than_one = 0.999;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "GLOMAP_CLIM_CALC_RH_FRAC_CLEAR";
  [[maybe_unused]] A1<double> qsatmr_1d(1, n_points);
  [[maybe_unused]] A1<double> q_clr_1d(1, n_points);
  [[maybe_unused]] A1<double> qsatmr_wat_1d(1, n_points);
  [[maybe_unused]] int loop = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  qsat_wat_mix(ptr(qsatmr_wat_1d), ptr(t_theta_levels_1d), ptr(p_theta_levels_1d), n_points);
  qsat(ptr(qsatmr_1d), ptr(t_theta_levels_1d), ptr(p_theta_levels_1d), n_points);
  lsp_qclear_64b(ptr(q_1d), ptr(qsatmr_1d), ptr(qsatmr_wat_1d), ptr(qcf_1d), ptr(cloud_liq_frac_1d), ptr(cloud_blk_frac_1d), ptr(rhcrit_1d), ptr(q_clr_1d), n_points);
  { const int _e1 = n_points;
  for (loop = 1; loop <= _e1; ++loop) {
    rh_clr_1d(loop) = (q_clr_1d(loop) / qsatmr_wat_1d(loop));
  } }
  { const int _e2 = n_points;
  for (loop = 1; loop <= _e2; ++loop) {
    if ((rh_clr_1d(loop) < 0.0)) {
      rh_clr_1d(loop) = 0.0;
    }
  } }
  { const int _e3 = n_points;
  for (loop = 1; loop <= _e3; ++loop) {
    if ((rh_clr_1d(loop) > less_than_one)) {
      rh_clr_1d(loop) = less_than_one;
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
