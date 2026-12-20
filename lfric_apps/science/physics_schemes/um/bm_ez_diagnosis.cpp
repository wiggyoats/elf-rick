// bm_ez_diagnosis (UM large_scale_cloud/bm_ez_diagnosis.f90), ported bit for bit.
#include "science/physics_schemes/um/bm_ez_diagnosis.hpp"

#include <cstddef>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void bm_ez_diagnosis(int row_length, const double* p_theta_levels, const double* tgrad_bm, const double* z_theta,
                     const double* ri_bm, const double* zh, const double* zhsc, const double* dzh,
                     const double* bl_type_7, int levels, const double* t, const double* q, bool l_mixing_ratio,
                     int* kez_inv, int* kez_bottom, int* kez_top) {
  using namespace cloud_inputs_mod;
  using pc2_constants_mod::bm_negative_init;
  using planet_constants_mod::grcp;
  using planet_constants_mod::kappa;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;

  auto ix = [row_length](int i, int k) { return std::size_t(i - 1) + std::size_t(row_length) * (k - 1); };

  std::vector<double> zh_eff(row_length);
  double alphal, mux, mukp1, alx, tlx, qs;
  bool l_turb;
  int kk;

  const double alphl = repsilon * lc / r;

  for (int k = 1; k <= levels; ++k) {
    for (int i = 1; i <= row_length; ++i) {
      kez_inv[ix(i, k)] = 1;
      kez_bottom[ix(i, k)] = 1;
      kez_top[ix(i, k)] = 1;
    }
  }

  if (i_bm_ez_opt == i_bm_ez_subcrit) {
    for (int i = 1; i <= row_length; ++i) {
      zh_eff[i - 1] = zh[i - 1] + fmax2(dzh[i - 1], 0.0);
      if (bl_type_7[i - 1] > 0.5) {
        zh_eff[i - 1] = fmax2(zh_eff[i - 1], zhsc[i - 1]);
      }
    }
  } else {
    for (int i = 1; i <= row_length; ++i) zh_eff[i - 1] = 0.0;
  }

  for (int k = 2; k <= levels - 3; ++k) {
    for (int i = 1; i <= row_length; ++i) {
      if (tgrad_bm[ix(i, k + 1)] > tgrad_bm[ix(i, k)] && tgrad_bm[ix(i, k + 1)] > tgrad_bm[ix(i, k + 2)] &&
          tgrad_bm[ix(i, k + 1)] > 0.1 * grcp && tgrad_bm[ix(i, k + 2)] > bm_negative_init &&
          tgrad_bm[ix(i, k)] > 0.0 &&
          ((z_theta[ix(i, k)] < 6.0e3 && i_bm_ez_opt == i_bm_ez_subcrit) || (i_bm_ez_opt == i_bm_ez_orig))) {
        kez_inv[ix(i, k)] = k;
        kez_bottom[ix(i, k)] = k - 1;
        kez_top[ix(i, k)] = k + 1;

        kk = k - 1;
        kez_inv[ix(i, kk)] = k;

        while (tgrad_bm[ix(i, kk)] < tgrad_bm[ix(i, kk + 1)] && tgrad_bm[ix(i, kk)] > 0.1 * grcp && kk > 2 &&
               z_theta[ix(i, k)] - z_theta[ix(i, kk)] < ez_max_bm) {
          kez_inv[ix(i, kk)] = k;
          kez_bottom[ix(i, k)] = kk;
          kk = kk - 1;
        }

        auto qsat_at = [&](double tl_, int kp) {
          if (l_mixing_ratio) {
            qsat_wat_mix(&qs, &tl_, &p_theta_levels[ix(i, kp)], 1);
          } else {
            qsat_wat(&qs, &tl_, &p_theta_levels[ix(i, kp)], 1);
          }
        };

        tlx = t[ix(i, k)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, k)], kappa);
        qsat_at(tlx, k);
        alphal = alphl * qs / (tlx * tlx);
        alx = 1.0 / (1.0 + (lcrcp * alphal));
        mux = alx * (q[ix(i, k)] - qs);

        tlx = t[ix(i, k + 1)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, k + 1)], kappa);
        qsat_at(tlx, k);
        alphal = alphl * qs / (tlx * tlx);
        alx = 1.0 / (1.0 + (lcrcp * alphal));
        mukp1 = alx * (q[ix(i, k + 1)] - qs);

        kk = k + 1;
        while ((kk < levels - 1) &&
               ((z_theta[ix(i, kk)] < 1.25 * z_theta[ix(i, k + 1)] &&
                 z_theta[ix(i, kk)] - z_theta[ix(i, k + 1)] < 250.0 && mux > mukp1) ||
                (kk == k + 2) || (kk == k + 1))) {
          tlx = t[ix(i, kk)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, kk)], kappa);
          qsat_at(tlx, k);
          alphal = alphl * qs / (tlx * tlx);
          alx = 1.0 / (1.0 + (lcrcp * alphal));
          mux = alx * (q[ix(i, kk)] - qs);

          tlx = t[ix(i, kk + 1)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, kk + 1)], kappa);
          qsat_at(tlx, k);
          alphal = alphl * qs / (tlx * tlx);
          alx = 1.0 / (1.0 + (lcrcp * alphal));
          mukp1 = alx * (q[ix(i, kk + 1)] - qs);

          kez_top[ix(i, k)] = kk;

          kk = kk + 1;
        }

        if (i_bm_ez_opt == i_bm_ez_subcrit) {
          l_turb = false;
          for (kk = kez_bottom[ix(i, k)]; kk <= kez_top[ix(i, k)]; ++kk) {
            if (ri_bm[ix(i, kk)] < 1.0) {
              l_turb = true;
            }
          }

          if (!(l_turb || z_theta[ix(i, kez_bottom[ix(i, k)])] <= zh_eff[i - 1])) {
            for (kk = kez_bottom[ix(i, k)]; kk <= kez_top[ix(i, k)]; ++kk) {
              kez_inv[ix(i, kk)] = 1;
            }
            kez_top[ix(i, k)] = 1;
            kez_bottom[ix(i, k)] = 1;
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics
