// mym_solve_simeq_gauss (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/mym_solve_simeq_gauss.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/hoc/modules/mym_option_mod.hpp"
#include "science/physics_schemes/hoc/gen/mym_simeq_solve_hepta.hpp"

namespace lfric::physics::hoc {

// mym_solve_simeq_gauss (mym_solve_simeq_gauss.f90 lines 46-198)
void mym_solve_simeq_gauss(double* qq_tsq_k_p, double* qq_qsq_k_p, double* qq_cov_k_p, double* aa_tsq_k_p, double* bb_tsq_k_p, double* cc_tsq_k_p, double* pp_tc_k_p, double* aa_qsq_k_p, double* bb_qsq_k_p, double* cc_qsq_k_p, double* pp_qc_k_p, double* aa_cov_k_p, double* bb_cov_k_p, double* cc_cov_k_p, double* pp_ct_k_p, double* pp_cq_k_p, double* tsq_k_p, double* qsq_k_p, double* cov_k_p) {
  using bl_option_mod::zero;
  using mym_option_mod::tke_levels;
  V1<double> qq_tsq_k{qq_tsq_k_p, 1};
  V1<double> qq_qsq_k{qq_qsq_k_p, 1};
  V1<double> qq_cov_k{qq_cov_k_p, 1};
  V1<double> aa_tsq_k{aa_tsq_k_p, 1};
  V1<double> bb_tsq_k{bb_tsq_k_p, 1};
  V1<double> cc_tsq_k{cc_tsq_k_p, 1};
  V1<double> pp_tc_k{pp_tc_k_p, 1};
  V1<double> aa_qsq_k{aa_qsq_k_p, 1};
  V1<double> bb_qsq_k{bb_qsq_k_p, 1};
  V1<double> cc_qsq_k{cc_qsq_k_p, 1};
  V1<double> pp_qc_k{pp_qc_k_p, 1};
  V1<double> aa_cov_k{aa_cov_k_p, 1};
  V1<double> bb_cov_k{bb_cov_k_p, 1};
  V1<double> cc_cov_k{cc_cov_k_p, 1};
  V1<double> pp_ct_k{pp_ct_k_p, 1};
  V1<double> pp_cq_k{pp_cq_k_p, 1};
  V1<double> tsq_k{tsq_k_p, 1};
  V1<double> qsq_k{qsq_k_p, 1};
  V1<double> cov_k{cov_k_p, 1};
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kt = uninit_value<int>();
  [[maybe_unused]] int kq = uninit_value<int>();
  [[maybe_unused]] int kc = uninit_value<int>();
  [[maybe_unused]] A1<double> aa(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> bb(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> cc(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> dd(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> ee(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> ff(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> gg(1, (3 * tke_levels));
  [[maybe_unused]] A1<double> qq(1, (3 * tke_levels));
  k = 1;
  kt = 1;
  kq = 2;
  kc = 3;
  bb(kc) = pp_ct_k(k);
  cc(kq) = zero;
  cc(kc) = pp_cq_k(k);
  dd(kt) = bb_tsq_k(k);
  dd(kq) = bb_qsq_k(k);
  dd(kc) = bb_cov_k(k);
  ee(kt) = zero;
  ee(kq) = pp_qc_k(k);
  ee(kc) = zero;
  ff(kt) = pp_tc_k(k);
  ff(kq) = zero;
  ff(kc) = zero;
  gg(kt) = cc_tsq_k(k);
  gg(kq) = cc_qsq_k(k);
  gg(kc) = cc_cov_k(k);
  qq(kt) = qq_tsq_k(k);
  qq(kq) = qq_qsq_k(k);
  qq(kc) = qq_cov_k(k);
  { const int _e1 = (tke_levels - 1);
  for (k = 2; k <= _e1; ++k) {
    kt = ((3 * k) - 2);
    kq = (kt + 1);
    kc = (kt + 2);
    aa(kt) = aa_tsq_k(k);
    aa(kq) = aa_qsq_k(k);
    aa(kc) = aa_cov_k(k);
    bb(kt) = zero;
    bb(kq) = zero;
    bb(kc) = pp_ct_k(k);
    cc(kt) = zero;
    cc(kq) = zero;
    cc(kc) = pp_cq_k(k);
    dd(kt) = bb_tsq_k(k);
    dd(kq) = bb_qsq_k(k);
    dd(kc) = bb_cov_k(k);
    ee(kt) = zero;
    ee(kq) = pp_qc_k(k);
    ee(kc) = zero;
    ff(kt) = pp_tc_k(k);
    ff(kq) = zero;
    ff(kc) = zero;
    gg(kt) = cc_tsq_k(k);
    gg(kq) = cc_qsq_k(k);
    gg(kc) = cc_cov_k(k);
    qq(kt) = qq_tsq_k(k);
    qq(kq) = qq_qsq_k(k);
    qq(kc) = qq_cov_k(k);
  } }
  k = tke_levels;
  kt = ((3 * k) - 2);
  kq = (kt + 1);
  kc = (kt + 2);
  aa(kt) = aa_tsq_k(k);
  aa(kq) = aa_qsq_k(k);
  aa(kc) = aa_cov_k(k);
  bb(kt) = zero;
  bb(kq) = zero;
  bb(kc) = pp_ct_k(k);
  cc(kt) = zero;
  cc(kq) = zero;
  cc(kc) = pp_cq_k(k);
  dd(kt) = bb_tsq_k(k);
  dd(kq) = bb_qsq_k(k);
  dd(kc) = bb_cov_k(k);
  ee(kt) = zero;
  ee(kq) = pp_qc_k(k);
  ff(kt) = pp_tc_k(k);
  qq(kt) = qq_tsq_k(k);
  qq(kq) = qq_qsq_k(k);
  qq(kc) = qq_cov_k(k);
  mym_simeq_solve_hepta(ptr(dd), ptr(ee), ptr(ff), ptr(gg), ptr(aa), ptr(bb), ptr(cc), ptr(qq));
  { const int _e2 = tke_levels;
  for (k = 1; k <= _e2; ++k) {
    kt = ((3 * k) - 2);
    kq = (kt + 1);
    kc = (kt + 2);
    tsq_k(k) = qq(kt);
    qsq_k(k) = qq(kq);
    cov_k(k) = qq(kc);
  } }
  return;
}

}  // namespace lfric::physics::hoc
