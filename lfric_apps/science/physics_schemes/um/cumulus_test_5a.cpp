// cumulus_test (UM convection/cumulus_test_5a.f90).
#include "science/physics_schemes/um/cumulus_test_5a.hpp"

#include <cmath>
#include <stdexcept>

#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"

namespace lfric::physics {

void cumulus_test(int npnts, int mbl, V1<int> ntml, V1<int> k_plume, V1<double> zhpar, V1<double> land_frac,
                  V2<double> qw, V2<double> cloud_fraction, V2<double> z_theta, V1<double> z_lcl, V1<int> nlcl,
                  V1<int> cumulus) {
  using bl_option_mod::sc_cftol;
  using bl_option_mod::zero;
  const int model_levels = nlsizes_namelist_mod::model_levels;
  A1<int> kcucheck(1, npnts);
  double grad_cld = uninit_value<double>(), grad_sub = uninit_value<double>();

  for (int ii = 1; ii <= npnts; ++ii) kcucheck(ii) = 1;
  for (int k = 2; k <= model_levels; ++k)
    for (int ii = 1; ii <= npnts; ++ii)
      if (z_theta(ii, k) > 2500.0 && kcucheck(ii) == 1) kcucheck(ii) = k - 1;

  if (cv_run_mod::l_cvdiag_ctop_qmax) {
    for (int ii = 1; ii <= npnts; ++ii) {
      kcucheck(ii) = kcucheck(ii) < ntml(ii) ? kcucheck(ii) : ntml(ii);
      if (kcucheck(ii) > nlcl(ii) + 2) {
        const int kk = kcucheck(ii);
        for (int k = nlcl(ii) + 2; k <= kk; ++k)
          if (qw(ii, k) < qw(ii, kcucheck(ii))) kcucheck(ii) = k;
      }
    }
  }

  for (int ii = 1; ii <= npnts; ++ii) {
    if (ntml(ii) - nlcl(ii) >= 3 && nlcl(ii) < mbl - 1 && zhpar(ii) - z_lcl(ii) >= 400.0) {
      if (zhpar(ii) >= 3000.0) {
        cumulus(ii) = 1;
        nlcl(ii) = nlcl(ii) > 2 ? nlcl(ii) : 2;
      } else if (nlcl(ii) > k_plume(ii)) {
        if (ntml(ii) > kcucheck(ii) && nlcl(ii) <= kcucheck(ii) - 2) {
          grad_cld = std::fabs(qw(ii, kcucheck(ii)) - qw(ii, nlcl(ii))) / (z_theta(ii, kcucheck(ii)) - z_theta(ii, nlcl(ii)));
        } else {
          grad_cld = std::fabs(qw(ii, ntml(ii)) - qw(ii, nlcl(ii))) / (z_theta(ii, ntml(ii)) - z_theta(ii, nlcl(ii)));
        }
        grad_sub = std::fabs(qw(ii, nlcl(ii)) - qw(ii, k_plume(ii))) / (z_theta(ii, nlcl(ii)) - z_theta(ii, k_plume(ii)));
        if (grad_cld > 1.10 * grad_sub) {
          if (ntml(ii) <= kcucheck(ii)) {
            grad_cld = std::fabs(qw(ii, ntml(ii) - 1) - qw(ii, nlcl(ii))) / (z_theta(ii, ntml(ii) - 1) - z_theta(ii, nlcl(ii)));
          }
          if (grad_cld > 1.10 * grad_sub) cumulus(ii) = 1;
        } else {
          if (nlcl(ii) - k_plume(ii) >= 2) {
            grad_sub = std::fabs(qw(ii, nlcl(ii) - 1) - qw(ii, k_plume(ii))) /
                       (z_theta(ii, nlcl(ii) - 1) - z_theta(ii, k_plume(ii)));
            if (grad_cld > 1.10 * grad_sub) cumulus(ii) = 1;
          }
          if (!cumulus(ii)) {
            if (ntml(ii) > kcucheck(ii) && nlcl(ii) <= kcucheck(ii) - 2) {
              grad_cld = std::fabs(qw(ii, kcucheck(ii)) - qw(ii, nlcl(ii) + 1)) /
                         (z_theta(ii, kcucheck(ii)) - z_theta(ii, nlcl(ii) + 1));
            } else {
              grad_cld = std::fabs(qw(ii, ntml(ii)) - qw(ii, nlcl(ii) + 1)) /
                         (z_theta(ii, ntml(ii)) - z_theta(ii, nlcl(ii) + 1));
            }
            if (grad_cld > 1.10 * grad_sub) cumulus(ii) = 1;
          }
        }
      }
    }
  }

  for (int ii = 1; ii <= npnts; ++ii) {
    int k = nlcl(ii);
    if ((land_frac(ii) > zero) && cumulus(ii) && ntml(ii) < mbl) {
      while (k <= ntml(ii) && cloud_fraction(ii, k) >= sc_cftol) k = k + 1;
      if (k == ntml(ii) + 1) cumulus(ii) = 0;
    }
  }
}

}  // namespace lfric::physics
