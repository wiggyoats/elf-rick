// mym_solve_simeq (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_solve_simeq.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_solve_simeq_gauss.hpp"

namespace lfric::physics::hoc {

// mym_solve_simeq (mym_solve_simeq.f90 lines 36-228)
void mym_solve_simeq(int bl_levels, double* qq_tsq_p, double* qq_qsq_p, double* qq_cov_p, double* aa_tsq_p, double* bb_tsq_p, double* cc_tsq_p, double* pp_tc_p, double* aa_qsq_p, double* bb_qsq_p, double* cc_qsq_p, double* pp_qc_p, double* aa_cov_p, double* bb_cov_p, double* cc_cov_p, double* pp_ct_p, double* pp_cq_p, double* tsq_p, double* qsq_p, double* cov_p) {
  using atm_fields_bounds_mod::tdims;
  using mym_option_mod::tke_levels;
  using mym_option_mod::simeq_solver;
  using mym_option_mod::bicgstab;
  using mym_option_mod::gauss;
  V3<double> qq_tsq{qq_tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> qq_qsq{qq_qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> qq_cov{qq_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> aa_tsq{aa_tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> bb_tsq{bb_tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> cc_tsq{cc_tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pp_tc{pp_tc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> aa_qsq{aa_qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> bb_qsq{bb_qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> cc_qsq{cc_qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pp_qc{pp_qc_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> aa_cov{aa_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> bb_cov{bb_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> cc_cov{cc_cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pp_ct{pp_ct_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> pp_cq{pp_cq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tke_levels)};
  V3<double> tsq{tsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> qsq{qsq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  V3<double> cov{cov_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels)};
  const int max_itr = 500;
  const double eps = 1.0e-15;
  const double tsq_scale = 1.0e0;
  const double qsq_scale = 1.0e6;
  const double cov_scale = 1.0e3;
  const double r_tsq_scale = (1.0 / tsq_scale);
  const double r_qsq_scale = (1.0 / qsq_scale);
  const double r_cov_scale = (1.0 / cov_scale);
  const double tc_scale = (tsq_scale * r_cov_scale);
  const double qc_scale = (qsq_scale * r_cov_scale);
  const double ct_scale = (cov_scale * r_tsq_scale);
  const double cq_scale = (cov_scale * r_qsq_scale);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "MYM_SOLVE_SIMEQ";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int endflag = uninit_value<int>();
  [[maybe_unused]] A1<double> qq_tsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> qq_qsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> qq_cov_k(1, tke_levels);
  [[maybe_unused]] A1<double> aa_tsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> bb_tsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> cc_tsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> pp_tc_k(1, tke_levels);
  [[maybe_unused]] A1<double> aa_qsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> bb_qsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> cc_qsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> pp_qc_k(1, tke_levels);
  [[maybe_unused]] A1<double> aa_cov_k(1, tke_levels);
  [[maybe_unused]] A1<double> bb_cov_k(1, tke_levels);
  [[maybe_unused]] A1<double> cc_cov_k(1, tke_levels);
  [[maybe_unused]] A1<double> pp_ct_k(1, tke_levels);
  [[maybe_unused]] A1<double> pp_cq_k(1, tke_levels);
  [[maybe_unused]] A1<double> tsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> qsq_k(1, tke_levels);
  [[maybe_unused]] A1<double> cov_k(1, tke_levels);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = tdims.j_end;
  for (j = tdims.j_start; j <= _e1; ++j) {
    { const int _e2 = tdims.i_end;
    for (i = tdims.i_start; i <= _e2; ++i) {
      { const int _e3 = tke_levels;
      for (k = 1; k <= _e3; ++k) {
        qq_tsq_k(k) = (qq_tsq(i, j, k) * tsq_scale);
        qq_qsq_k(k) = (qq_qsq(i, j, k) * qsq_scale);
        qq_cov_k(k) = (qq_cov(i, j, k) * cov_scale);
        aa_tsq_k(k) = aa_tsq(i, j, k);
        bb_tsq_k(k) = bb_tsq(i, j, k);
        cc_tsq_k(k) = cc_tsq(i, j, k);
        pp_tc_k(k) = (pp_tc(i, j, k) * tc_scale);
        aa_qsq_k(k) = aa_qsq(i, j, k);
        bb_qsq_k(k) = bb_qsq(i, j, k);
        cc_qsq_k(k) = cc_qsq(i, j, k);
        pp_qc_k(k) = (pp_qc(i, j, k) * qc_scale);
        aa_cov_k(k) = aa_cov(i, j, k);
        bb_cov_k(k) = bb_cov(i, j, k);
        cc_cov_k(k) = cc_cov(i, j, k);
        pp_ct_k(k) = (pp_ct(i, j, k) * ct_scale);
        pp_cq_k(k) = (pp_cq(i, j, k) * cq_scale);
      } }
      if ((simeq_solver == bicgstab)) {
        throw std::runtime_error("mym_solve_simeq: lines 189-206 not ported (not run in the BOMEX reference)");
      } else if ((simeq_solver == gauss)) {
        mym_solve_simeq_gauss(ptr(qq_tsq_k), ptr(qq_qsq_k), ptr(qq_cov_k), ptr(aa_tsq_k), ptr(bb_tsq_k), ptr(cc_tsq_k), ptr(pp_tc_k), ptr(aa_qsq_k), ptr(bb_qsq_k), ptr(cc_qsq_k), ptr(pp_qc_k), ptr(aa_cov_k), ptr(bb_cov_k), ptr(cc_cov_k), ptr(pp_ct_k), ptr(pp_cq_k), ptr(tsq_k), ptr(qsq_k), ptr(cov_k));
      }
      { const int _e4 = tke_levels;
      for (k = 1; k <= _e4; ++k) {
        tsq(i, j, k) = (tsq_k(k) * r_tsq_scale);
        qsq(i, j, k) = (qsq_k(k) * r_qsq_scale);
        cov(i, j, k) = (cov_k(k) * r_cov_scale);
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::hoc
