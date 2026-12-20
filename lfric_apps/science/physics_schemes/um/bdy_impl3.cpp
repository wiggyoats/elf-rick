// bdy_impl3 (UM boundary_layer/bdy_impl3.f90), ported for the lfric_atm BOMEX configuration.
#include "science/physics_schemes/um/bdy_impl3.hpp"

#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {
// (-1) ** n for n >= 0
inline int m1pow(int n) { return n % 2 == 0 ? 1 : -1; }
}  // namespace

void bdy_impl3(int n, int bl_levels, bool l_correct, V2<double> q, V2<double> qcl, V2<double> qcf,
               V2<double> q_latest, V2<double> qcl_latest, V2<double> qcf_latest, V2<double> t, V2<double> t_latest,
               V2<double> dtrdz_charney_grid, V2<double> rhokh, V2<double> rdz_charney_grid, V1<double> gamma1,
               V1<double> gamma2, V1<double> gamma_in, V2<double> r_theta_levels, V2<double> r_rho_levels,
               V1<int> k_blend_tq, V2<double> fqw, V2<double> ftl, V2<double> dqw, V2<double> dtl,
               V2<double> dqw_nt, V2<double> dtl_nt, V2<double> qw, V2<double> tl, V2<double> ct_ctq,
               V1<double> dqw1_1, V1<double> dtl1_1, V1<double> ctctq1_1) {
  const double one = bl_option_mod::one;
  const double lcrcp = planet_constants_mod::lcrcp, lsrcp = planet_constants_mod::lsrcp;  // lcrcp_bl, lsrcp_bl
  A2<double> dqw1(1, n, 1, bl_levels), dtl1(1, n, 1, bl_levels), ctctq1(1, n, 1, bl_levels);
  A1<double> ct_prod(1, n), temp(1, n);
  double at, rbt, am, rbm, r_sq, rr_sq;
  (void)am; (void)rbm;
  const int blm1 = bl_levels - 1;

  if (l_correct) {
    for (int k = 1; k <= bl_levels; ++k) {
      for (int i = 1; i <= n; ++i) {
        dqw_nt(i, k) = q_latest(i, k) + qcl_latest(i, k) + qcf_latest(i, k) - q(i, k) - qcl(i, k) - qcf(i, k);
        dtl_nt(i, k) = t_latest(i, k) - lcrcp * qcl_latest(i, k) - lsrcp * qcf_latest(i, k) -
                       (t(i, k) - lcrcp * qcl(i, k) - lsrcp * qcf(i, k));
      }
    }
    for (int k = 2; k <= bl_levels; ++k) {
      for (int i = 1; i <= n; ++i) {
        ftl(i, k) = ftl(i, k) - rhokh(i, k) * (dtl(i, k) - dtl(i, k - 1)) * rdz_charney_grid(i, k);
        fqw(i, k) = fqw(i, k) - rhokh(i, k) * (dqw(i, k) - dqw(i, k - 1)) * rdz_charney_grid(i, k);
      }
    }
  } else {
    for (int k = 1; k <= bl_levels; ++k) {
      for (int i = 1; i <= n; ++i) {
        qw(i, k) = q(i, k) + qcl(i, k) + qcf(i, k);
        tl(i, k) = t(i, k) - lcrcp * qcl(i, k) - lsrcp * qcf(i, k);
        dqw_nt(i, k) = q_latest(i, k) + qcl_latest(i, k) + qcf_latest(i, k) - qw(i, k);
        dtl_nt(i, k) = t_latest(i, k) - lcrcp * qcl_latest(i, k) - lsrcp * qcf_latest(i, k) - tl(i, k);
      }
    }
  }

  // Top level
  for (int i = 1; i <= n; ++i) {
    r_sq = r_rho_levels(i, bl_levels) * r_rho_levels(i, bl_levels);
    dqw(i, bl_levels) = (dtrdz_charney_grid(i, bl_levels) * (r_sq * fqw(i, bl_levels)) + dqw_nt(i, bl_levels)) * gamma2(i);
    dtl(i, bl_levels) = (dtrdz_charney_grid(i, bl_levels) * (r_sq * ftl(i, bl_levels)) + dtl_nt(i, bl_levels)) * gamma2(i);
    ct_ctq(i, bl_levels) = -dtrdz_charney_grid(i, bl_levels) * gamma1(i) * (rhokh(i, bl_levels) * r_sq) *
                           rdz_charney_grid(i, bl_levels);
    rbt = one / (one - ct_ctq(i, bl_levels));
    dqw(i, bl_levels) = rbt * dqw(i, bl_levels);
    dtl(i, bl_levels) = rbt * dtl(i, bl_levels);
    ct_ctq(i, bl_levels) = rbt * ct_ctq(i, bl_levels);
  }

  // Downward sweep
  for (int k = blm1; k >= 2; --k) {
    for (int i = 1; i <= n; ++i) {
      r_sq = r_rho_levels(i, k) * r_rho_levels(i, k);
      rr_sq = r_rho_levels(i, k + 1) * r_rho_levels(i, k + 1);
      dqw(i, k) = (-dtrdz_charney_grid(i, k) * ((rr_sq * fqw(i, k + 1)) - (r_sq * fqw(i, k))) + dqw_nt(i, k)) * gamma2(i);
      dtl(i, k) = (-dtrdz_charney_grid(i, k) * ((rr_sq * ftl(i, k + 1)) - (r_sq * ftl(i, k))) + dtl_nt(i, k)) * gamma2(i);
      at = -dtrdz_charney_grid(i, k) * gamma1(i) * (rr_sq * rhokh(i, k + 1)) * rdz_charney_grid(i, k + 1);
      ct_ctq(i, k) = -dtrdz_charney_grid(i, k) * gamma1(i) * (r_sq * rhokh(i, k)) * rdz_charney_grid(i, k);
      dqw(i, k) = (dqw(i, k) - at * dqw(i, k + 1));
      dtl(i, k) = (dtl(i, k) - at * dtl(i, k + 1));
      temp(i) = (one - ct_ctq(i, k) - at * (one + ct_ctq(i, k + 1)));
    }
    for (int i = 1; i <= n; ++i) temp(i) = (one / temp(i));
    for (int i = 1; i <= n; ++i) {
      dqw(i, k) = temp(i) * dqw(i, k);
      dtl(i, k) = temp(i) * dtl(i, k);
      ct_ctq(i, k) = temp(i) * ct_ctq(i, k);
    }
  }

  if (!l_correct) {
    // Predictor: coefficients for the surface coupling (the first-level solution)
    for (int i = 1; i <= n; ++i) {
      r_sq = r_rho_levels(i, bl_levels) * r_rho_levels(i, bl_levels);
      dqw1(i, bl_levels) = dtrdz_charney_grid(i, bl_levels) * (r_sq * fqw(i, bl_levels)) + dqw_nt(i, bl_levels);
      dtl1(i, bl_levels) = dtrdz_charney_grid(i, bl_levels) * (r_sq * ftl(i, bl_levels)) + dtl_nt(i, bl_levels);
      ctctq1(i, bl_levels) = -dtrdz_charney_grid(i, bl_levels) * gamma_in(bl_levels) * r_sq * rhokh(i, bl_levels) *
                             rdz_charney_grid(i, bl_levels);
      rbt = one / (one - ctctq1(i, bl_levels));
      dqw1(i, bl_levels) = rbt * dqw1(i, bl_levels);
      dtl1(i, bl_levels) = rbt * dtl1(i, bl_levels);
      ctctq1(i, bl_levels) = rbt * ctctq1(i, bl_levels);
    }
    for (int k = blm1; k >= 2; --k) {
      for (int i = 1; i <= n; ++i) {
        r_sq = r_rho_levels(i, k) * r_rho_levels(i, k);
        rr_sq = r_rho_levels(i, k + 1) * r_rho_levels(i, k + 1);
        dqw1(i, k) = -dtrdz_charney_grid(i, k) * ((rr_sq * fqw(i, k + 1)) - (r_sq * fqw(i, k))) + dqw_nt(i, k);
        dtl1(i, k) = -dtrdz_charney_grid(i, k) * ((rr_sq * ftl(i, k + 1)) - (r_sq * ftl(i, k))) + dtl_nt(i, k);
        at = -dtrdz_charney_grid(i, k) * gamma_in(k + 1) * (rr_sq * rhokh(i, k + 1)) * rdz_charney_grid(i, k + 1);
        ctctq1(i, k) = -dtrdz_charney_grid(i, k) * gamma_in(k) * (r_sq * rhokh(i, k)) * rdz_charney_grid(i, k);
        dqw1(i, k) = (dqw1(i, k) - at * dqw1(i, k + 1));
        dtl1(i, k) = (dtl1(i, k) - at * dtl1(i, k + 1));
        temp(i) = (one - ctctq1(i, k) - at * (one + ctctq1(i, k + 1)));
      }
      for (int i = 1; i <= n; ++i) temp(i) = (one / temp(i));
      for (int i = 1; i <= n; ++i) {
        dqw1(i, k) = temp(i) * dqw1(i, k);
        dtl1(i, k) = temp(i) * dtl1(i, k);
        ctctq1(i, k) = temp(i) * ctctq1(i, k);
      }
    }
    for (int i = 1; i <= n; ++i) {
      r_sq = r_rho_levels(i, 2) * r_rho_levels(i, 2);
      dqw1(i, 1) = -dtrdz_charney_grid(i, 1) * (r_sq * fqw(i, 2)) + dqw_nt(i, 1);
      dtl1(i, 1) = -dtrdz_charney_grid(i, 1) * (r_sq * ftl(i, 2)) + dtl_nt(i, 1);
      at = -dtrdz_charney_grid(i, 1) * gamma_in(2) * (r_sq * rhokh(i, 2)) * rdz_charney_grid(i, 2);
      rbt = one / (one - at * (one + ctctq1(i, 2)));
      dqw1(i, 1) = rbt * (dqw1(i, 1) - at * dqw1(i, 2));
      dtl1(i, 1) = rbt * (dtl1(i, 1) - at * dtl1(i, 2));
      r_sq = r_theta_levels(i, 0) * r_theta_levels(i, 0);
      ctctq1(i, 1) = -(r_sq * dtrdz_charney_grid(i, 1)) * rbt;
    }
    for (int i = 1; i <= n; ++i) {
      dtl1_1(i) = dtl1(i, k_blend_tq(i));
      dqw1_1(i) = dqw1(i, k_blend_tq(i));
      ct_prod(i) = ctctq1(i, k_blend_tq(i));
      for (int k = k_blend_tq(i) - 1; k >= 1; --k) {
        dtl1_1(i) = dtl1_1(i) + m1pow(k_blend_tq(i) + k) * dtl1(i, k) * ct_prod(i);
        dqw1_1(i) = dqw1_1(i) + m1pow(k_blend_tq(i) + k) * dqw1(i, k) * ct_prod(i);
        ct_prod(i) = ct_prod(i) * ctctq1(i, k);
      }
      ctctq1_1(i) = m1pow(k_blend_tq(i) + 1) * ct_prod(i);
    }
  } else {
    // Corrector
    for (int i = 1; i <= n; ++i) {
      r_sq = r_rho_levels(i, 1) * r_rho_levels(i, 1);
      rr_sq = r_rho_levels(i, 2) * r_rho_levels(i, 2);
      dqw(i, 1) = gamma2(i) * (-dtrdz_charney_grid(i, 1) * ((rr_sq * fqw(i, 2)) - (r_sq * fqw(i, 1))) + dqw_nt(i, 1));
      dtl(i, 1) = gamma2(i) * (-dtrdz_charney_grid(i, 1) * ((rr_sq * ftl(i, 2)) - (r_sq * ftl(i, 1))) + dtl_nt(i, 1));
      at = -dtrdz_charney_grid(i, 1) * gamma1(i) * (rr_sq * rhokh(i, 2)) * rdz_charney_grid(i, 2);
      rbt = one / (one - at * (one + ct_ctq(i, 2)));
      dqw(i, 1) = rbt * (dqw(i, 1) - at * dqw(i, 2));
      dtl(i, 1) = rbt * (dtl(i, 1) - at * dtl(i, 2));
      r_sq = r_theta_levels(i, 0) * r_theta_levels(i, 0);
      ct_ctq(i, 1) = -(r_sq * dtrdz_charney_grid(i, 1)) * rbt;
    }
  }
}

}  // namespace lfric::physics
