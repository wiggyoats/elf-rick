// bdy_impl4 (UM boundary_layer/bdy_impl4.f90), ported for the lfric_atm BOMEX configuration.
#include "science/physics_schemes/um/bdy_impl4.hpp"

#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void bdy_impl4(int n, int bl_levels, bool l_correct, V1<double> gamma1, V1<double> gamma2,
               V2<double> rdz_charney_grid, V2<double> r_rho_levels, V2<double> dtrdz_charney_grid,
               V2<double> ct_ctq, V2<double> dqw_nt, V2<double> dtl_nt, V2<double> qw, V2<double> tl,
               V2<double> fqw, V2<double> ftl, V2<double> fqw_star, V2<double> ftl_star, V2<double> dqw,
               V2<double> dtl, V2<double> rhokh, bool l_ftl, bool l_fqw, V2<double> t_latest, V2<double> q_latest) {
  const double cp = planet_constants_mod::cp;  // cp_bl
  double r_sq, rbt, at;

  if (!l_correct) {
    for (int i = 1; i <= n; ++i) {
      r_sq = r_rho_levels(i, 1) * r_rho_levels(i, 1);
      rhokh(i, 2) = r_sq * rhokh(i, 2);
      fqw(i, 1) = r_sq * fqw(i, 1);
      ftl(i, 1) = r_sq * ftl(i, 1);
      fqw(i, 2) = r_sq * fqw(i, 2);
      ftl(i, 2) = r_sq * ftl(i, 2);

      dqw(i, 1) = gamma2(i) * (-dtrdz_charney_grid(i, 1) * (fqw(i, 2) - fqw(i, 1)) + dqw_nt(i, 1));
      dtl(i, 1) = gamma2(i) * (-dtrdz_charney_grid(i, 1) * (ftl(i, 2) - ftl(i, 1)) + dtl_nt(i, 1));

      at = -dtrdz_charney_grid(i, 1) * gamma1(i) * rhokh(i, 2) * rdz_charney_grid(i, 2);
      rbt = 1.0 / (1.0 - at * (1.0 + ct_ctq(i, 2)));
      dqw(i, 1) = rbt * (dqw(i, 1) - at * dqw(i, 2));
      dtl(i, 1) = rbt * (dtl(i, 1) - at * dtl(i, 2));

      rhokh(i, 2) = rhokh(i, 2) / r_sq;
      fqw(i, 1) = fqw(i, 1) / r_sq;
      ftl(i, 1) = ftl(i, 1) / r_sq;
      fqw(i, 2) = fqw(i, 2) / r_sq;
      ftl(i, 2) = ftl(i, 2) / r_sq;
    }
  }

  for (int i = 1; i <= n; ++i) {
    tl(i, 1) = tl(i, 1) + dtl(i, 1);
    qw(i, 1) = qw(i, 1) + dqw(i, 1);
  }

  // (the OMP segment loop over ii is a single block of tdims%i_len points here)
  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      dtl(i, k) = dtl(i, k) - ct_ctq(i, k) * dtl(i, k - 1);
      tl(i, k) = tl(i, k) + dtl(i, k);
      dqw(i, k) = dqw(i, k) - ct_ctq(i, k) * dqw(i, k - 1);
      qw(i, k) = qw(i, k) + dqw(i, k);
    }
  }

  if (l_ftl) {
    if (!l_correct) {
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i)
          ftl_star(i, k) = gamma2(i) * ftl(i, k) - gamma1(i) * rhokh(i, k) * rdz_charney_grid(i, k) * (dtl(i, k) - dtl(i, k - 1));
    } else {
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i)
          ftl(i, k) = ftl_star(i, k) + gamma2(i) * ftl(i, k) -
                      gamma1(i) * rhokh(i, k) * rdz_charney_grid(i, k) * (dtl(i, k) - dtl(i, k - 1));
    }
  }

  if (l_fqw) {
    if (!l_correct) {
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i)
          fqw_star(i, k) = gamma2(i) * fqw(i, k) - gamma1(i) * rhokh(i, k) * rdz_charney_grid(i, k) * (dqw(i, k) - dqw(i, k - 1));
    } else {
      for (int k = 2; k <= bl_levels; ++k)
        for (int i = 1; i <= n; ++i)
          fqw(i, k) = fqw_star(i, k) + gamma2(i) * fqw(i, k) -
                      gamma1(i) * rhokh(i, k) * rdz_charney_grid(i, k) * (dqw(i, k) - dqw(i, k - 1));
    }
  }

  if (l_correct) {
    for (int k = 2; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) ftl(i, k) = ftl(i, k) * cp;
    for (int k = 1; k <= bl_levels; ++k)
      for (int i = 1; i <= n; ++i) {
        t_latest(i, k) = tl(i, k);
        q_latest(i, k) = qw(i, k);
      }
  }
}

}  // namespace lfric::physics
