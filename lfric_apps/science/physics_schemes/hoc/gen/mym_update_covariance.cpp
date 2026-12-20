// mym_update_covariance (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_update_covariance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_const_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_diff_matcoef.hpp"
#include "science/physics_schemes/hoc/gen/mym_solve_simeq.hpp"

namespace lfric::physics::hoc {

// mym_update_covariance (mym_update_covariance.f90 lines 37-280)
void mym_update_covariance(int bl_levels, double* z_uv_p, double* z_tq_p, double* qkw_p, double* el_p, double* dfm_p, double* pdt_tsq_p, double* pdt_cov_p, double* pdt_res_p, double* pdq_qsq_p, double* pdq_cov_p, double* pdq_res_p, double* pdc_cov_p, double* pdc_tsq_p, double* pdc_qsq_p, double* pdc_res_p, double* tsq_p, double* qsq_p, double* cov_p) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::tdims_s;
  using atm_fields_bounds_mod::pdims;
  using mym_const_mod::b2;
  using mym_const_mod::coef_trbvar_diff;
  using mym_option_mod::l_my_extra_level;
  using mym_option_mod::tke_levels;
  using timestep_mod::timestep;
  V3<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, ((bl_levels + 1))};
  V3<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qkw{qkw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> el{el_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> dfm{dfm_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 1, (bl_levels)};
  V3<double> pdt_tsq{pdt_tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdt_cov{pdt_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdt_res{pdt_res_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdq_qsq{pdq_qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdq_cov{pdq_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdq_res{pdq_res_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdc_cov{pdc_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdc_tsq{pdc_tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdc_qsq{pdc_qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pdc_res{pdc_res_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> tsq{tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq{qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov{cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_UPDATE_COVARIANCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int k_start = uninit_value<int>();
  [[maybe_unused]] double elem = uninit_value<double>();
  [[maybe_unused]] double disp_coef = uninit_value<double>();
  [[maybe_unused]] A3<double> aa(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qq_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qq_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> qq_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_tsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pp_tc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_qsq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pp_qc(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> aa_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> bb_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> cc_cov(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pp_ct(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] A3<double> pp_cq(tdims.i_start, tdims.i_end, tdims.j_start, tdims.j_end, 1, tke_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  mym_diff_matcoef(bl_levels, coef_trbvar_diff, ptr(z_uv), ptr(z_tq), ptr(dfm), ptr(aa), ptr(bb), ptr(cc));
  if (l_my_extra_level) {
    k_start = 1;
  } else {
    k_start = 2;
  }
  { const int _e1 = tke_levels;
  for (k = k_start; k <= _e1; ++k) {
    { const int _e2 = tdims.j_end;
    for (j = tdims.j_start; j <= _e2; ++j) {
      { const int _e3 = tdims.i_end;
      for (i = tdims.i_start; i <= _e3; ++i) {
        disp_coef = ((2.0 * qkw(i, j, k)) / ((b2 * el(i, j, k))));
        elem = ((1.0 - (bb(i, j, k) * timestep)) + (timestep * disp_coef));
        bb_tsq(i, j, k) = (elem - ((2.0 * pdt_tsq(i, j, k)) * timestep));
        bb_qsq(i, j, k) = (elem - ((2.0 * pdq_qsq(i, j, k)) * timestep));
        bb_cov(i, j, k) = (elem - ((2.0 * pdc_cov(i, j, k)) * timestep));
        qq_tsq(i, j, k) = (tsq(i, j, k) + ((2.0 * pdt_res(i, j, k)) * timestep));
        qq_qsq(i, j, k) = (qsq(i, j, k) + ((2.0 * pdq_res(i, j, k)) * timestep));
        qq_cov(i, j, k) = (cov(i, j, k) + ((2.0 * pdc_res(i, j, k)) * timestep));
        elem = (-(aa(i, j, k) * timestep));
        aa_tsq(i, j, k) = elem;
        aa_qsq(i, j, k) = elem;
        aa_cov(i, j, k) = elem;
        elem = (-(cc(i, j, k) * timestep));
        cc_tsq(i, j, k) = elem;
        cc_qsq(i, j, k) = elem;
        cc_cov(i, j, k) = elem;
        pp_tc(i, j, k) = (-((2.0 * pdt_cov(i, j, k)) * timestep));
        pp_qc(i, j, k) = (-((2.0 * pdq_cov(i, j, k)) * timestep));
        pp_ct(i, j, k) = (-((2.0 * pdc_tsq(i, j, k)) * timestep));
        pp_cq(i, j, k) = (-((2.0 * pdc_qsq(i, j, k)) * timestep));
      } }
    } }
  } }
  { const int _e4 = tdims.j_end;
  for (j = tdims.j_start; j <= _e4; ++j) {
    { const int _e5 = tdims.i_end;
    for (i = tdims.i_start; i <= _e5; ++i) {
      aa_tsq(i, j, k_start) = 0.0;
      aa_qsq(i, j, k_start) = 0.0;
      aa_cov(i, j, k_start) = 0.0;
      cc_tsq(i, j, tke_levels) = 0.0;
      cc_qsq(i, j, tke_levels) = 0.0;
      cc_cov(i, j, tke_levels) = 0.0;
    } }
  } }
  if ((!l_my_extra_level)) {
    { const int _e6 = tdims.j_end;
    for (j = tdims.j_start; j <= _e6; ++j) {
      { const int _e7 = tdims.i_end;
      for (i = tdims.i_start; i <= _e7; ++i) {
        bb_tsq(i, j, 1) = 1.0;
        bb_qsq(i, j, 1) = 1.0;
        bb_cov(i, j, 1) = 1.0;
        qq_tsq(i, j, 1) = 0.0;
        qq_qsq(i, j, 1) = 0.0;
        qq_cov(i, j, 1) = 0.0;
        aa_tsq(i, j, 1) = 0.0;
        aa_qsq(i, j, 1) = 0.0;
        aa_cov(i, j, 1) = 0.0;
        cc_tsq(i, j, 1) = 0.0;
        cc_qsq(i, j, 1) = 0.0;
        cc_cov(i, j, 1) = 0.0;
        pp_tc(i, j, 1) = 0.0;
        pp_qc(i, j, 1) = 0.0;
        pp_ct(i, j, 1) = 0.0;
        pp_cq(i, j, 1) = 0.0;
      } }
    } }
  }
  mym_solve_simeq(bl_levels, ptr(qq_tsq), ptr(qq_qsq), ptr(qq_cov), ptr(aa_tsq), ptr(bb_tsq), ptr(cc_tsq), ptr(pp_tc), ptr(aa_qsq), ptr(bb_qsq), ptr(cc_qsq), ptr(pp_qc), ptr(aa_cov), ptr(bb_cov), ptr(cc_cov), ptr(pp_ct), ptr(pp_cq), ptr(tsq), ptr(qsq), ptr(cov));
  return;
}

}  // namespace lfric::physics::hoc
