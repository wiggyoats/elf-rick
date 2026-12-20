// lsp_froude_moist (UM large_scale_precipitation/lsp_froude_moist.f90).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_froude_moist.hpp"

#include <cmath>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

// lsp_froude_moist
void lsp_froude_moist(int levels, int points, const double* u, const double* v, const double* theta,
                      const double* rho_levels, const double* theta_levels, double* hmteff, double* zb) {
  constexpr double lambdaz_min = 250.0, lambdaz_max = 3000.0, nsq_neutral = 1.0e-6, zav_converge = 0.05;
  constexpr int zav_iterate = 5;
  const double g = planet_constants_mod::g;
  const double fcrit = mphys_inputs_mod::fcrit;

  const std::size_t n = std::size_t(points) * levels;
  svec<double> nsq(n);
  svec<double> ulow(points), vlow(points), modu(points), nlow(points), zneu(points), zav(points),
      zav1(points), u_n(points), nav(points), uav(points), vav(points), fav(points), mt_high(points);
  svec<int> ktop(points), kbot(points);
  svec<char> l_sfblock(points), l_cont(points), l_cont2(points), l_cont3(points);
  double zav_new, dzt = 0.0, dzb = 0.0, dzu = 0.0, wind;
  auto X = [&](int i, int k) { return std::size_t(i - 1) + std::size_t(points) * (k - 1); };

  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= points; ++i) nsq[X(i, k)] = 0.0;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    mt_high[j] = hmteff[j];
    ulow[j] = 0.0;
    vlow[j] = 0.0;
    nlow[j] = 0.0;
    ktop[j] = 2;
    kbot[j] = 1;
    zneu[j] = 0.0;
    uav[j] = 0.0;
    vav[j] = 0.0;
    nav[j] = 0.0;
    l_sfblock[j] = true;
    if ((mt_high[j] <= 0.0) || (u[X(i, 1)] == 0.0)) l_sfblock[j] = false;
    l_cont[j] = true;
    l_cont2[j] = true;
    l_cont3[j] = true;
  }

  for (int k = 2; k <= levels - 1; ++k) {
    for (int i = 1; i <= points; ++i) {
      if (l_sfblock[i - 1]) {
        nsq[X(i, k)] = 2.0 * g * (theta[X(i, k)] - theta[X(i, k - 1)]) /
                       ((theta[X(i, k)] + theta[X(i, k - 1)]) * (theta_levels[X(i, k)] - theta_levels[X(i, k - 1)]));
      }
    }
  }
  for (int i = 1; i <= points; ++i) {
    nsq[X(i, 1)] = nsq[X(i, 2)];
    nsq[X(i, levels)] = nsq[X(i, levels - 1)];
  }

  for (int k = 1; k <= levels; ++k) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (l_sfblock[j]) {
        if (theta_levels[X(i, k)] <= 0.5 * mt_high[j]) kbot[j] = k;
        if (theta_levels[X(i, k)] < mt_high[j]) ktop[j] = k + 1;
      }
    }
  }

  for (int k = 2; k <= levels - 1; ++k) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (l_sfblock[j]) {
        if ((k > kbot[j]) && (k <= ktop[j])) {
          dzt = theta_levels[X(i, k)] - 0.5 * mt_high[j];
          dzb = theta_levels[X(i, k)] - theta_levels[X(i, k - 1)];
          if (k == kbot[j] + 1) {
            dzu = 0;
            dzb = dzt;
          } else {
            dzu = theta_levels[X(i, k - 1)] - 0.5 * mt_high[j];
          }
          if (k == ktop[j]) {
            if (k == kbot[j] + 1) {
              dzb = dzt;
            } else {
              dzt = mt_high[j] - 0.5 * mt_high[j];
              dzb = mt_high[j] - theta_levels[X(i, k - 1)];
            }
          }
          ulow[j] = (ulow[j] * dzu + u[X(i, k)] * dzb) / dzt;
          vlow[j] = (vlow[j] * dzu + v[X(i, k)] * dzb) / dzt;
          nlow[j] = (nlow[j] * dzu + nsq[X(i, k)] * dzb) / dzt;
        }
      }
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (l_sfblock[j]) {
      modu[j] = std::sqrt(ulow[j] * ulow[j] + vlow[j] * vlow[j]);
      if (modu[j] <= 0.0) {
        l_sfblock[j] = false;
        zb[j] = mt_high[j];
        hmteff[j] = 0.0;
        fav[j] = -2;
      }
      if (nlow[j] > 0.0) {
        nlow[j] = std::sqrt(nlow[j]);
      } else {
        nlow[j] = 0.0;
        l_sfblock[j] = false;
      }
    }
  }

  for (int k = 1; k <= levels; ++k) {
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (l_sfblock[j]) {
        if (l_cont[j]) {
          if (nsq[X(i, k)] < nsq_neutral) {
            zneu[j] = rho_levels[X(i, k)];
          } else {
            l_cont[j] = false;
          }
        }
      }
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (l_sfblock[j]) {
      if (zneu[j] > mt_high[j]) {
        zav1[j] = zneu[j];
      } else {
        zav1[j] = mt_high[j];
      }
      zav[j] = zav1[j];
    }
  }

  for (int ii = 1; ii <= zav_iterate; ++ii) {
    for (int i = 1; i <= points; ++i) l_cont3[i - 1] = true;
    for (int k = 2; k <= levels - 1; ++k) {
      for (int i = 1; i <= points; ++i) {
        const int j = i - 1;
        if (l_sfblock[j]) {
          if (l_cont2[j]) {
            if (l_cont3[j]) {
              if (theta_levels[X(i, k)] < zav[j]) {
                dzt = theta_levels[X(i, k)];
                if (k == 2) {
                  dzb = dzt;
                } else {
                  dzb = theta_levels[X(i, k)] - theta_levels[X(i, k - 1)];
                }
              } else {
                dzt = zav[j];
                if (k == 2) {
                  dzb = dzt;
                } else {
                  dzb = zav[j] - theta_levels[X(i, k - 1)];
                  l_cont3[j] = false;
                }
              }
              uav[j] = (uav[j] * theta_levels[X(i, k - 1)] + u[X(i, k)] * dzb) / dzt;
              vav[j] = (vav[j] * theta_levels[X(i, k - 1)] + v[X(i, k)] * dzb) / dzt;
              nav[j] = (nav[j] * theta_levels[X(i, k - 1)] + nsq[X(i, k)] * dzb) / dzt;
            }
          }
        }
      }
    }
    for (int i = 1; i <= points; ++i) {
      const int j = i - 1;
      if (l_sfblock[j]) {
        if (l_cont2[j]) {
          wind = (ulow[j] * uav[j] + vlow[j] * vav[j]) / modu[j];
          wind = std::fabs(wind);
          if (nav[j] > nsq_neutral) {
            u_n[j] = wind / std::sqrt(nav[j]);
          } else {
            u_n[j] = wind / std::sqrt(nsq_neutral);
          }
          u_n[j] = fmax2(lambdaz_min, u_n[j]);
          u_n[j] = fmin2(lambdaz_max, u_n[j]);
          zav_new = zav1[j] + u_n[j];
          if ((zav[j] < zav_new * (1.0 + zav_converge)) && (zav[j] > zav_new * (1.0 - zav_converge))) {
            l_cont2[j] = false;
          }
          zav[j] = zav_new;
        }
      }
    }
  }

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    l_cont[j] = true;
    if (l_sfblock[j]) {
      if (nav[j] > 0.0) {
        fav[j] = u_n[j] / mt_high[j];
      } else {
        fav[j] = -1.0;
      }
      if ((fav[j] > 0.0) && ((fcrit - fav[j]) > 0.0)) {
        zb[j] = mt_high[j] * (1 - fav[j] / fcrit);
        hmteff[j] = mt_high[j] - zb[j];
      } else {
        zb[j] = 0.0;
        hmteff[j] = mt_high[j];
      }
    }
  }
}

}  // namespace lfric::physics
