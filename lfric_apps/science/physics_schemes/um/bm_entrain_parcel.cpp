// bm_entrain_parcel (UM large_scale_cloud/bm_entrain_parcel.f90).
#include "science/physics_schemes/um/bm_entrain_parcel.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void bm_entrain_parcel(int row_length, int nlevels, const double* zh, const double* zhsc, const double* dzh,
                       const double* bl_type_7, const double* z_theta, const double* bl_w_var,
                       const double* tau_dec_bm, const double* tau_hom_bm, const double* mix_len_bm,
                       const double* tl_in, const double* qt_in, double* tl_below, double* qt_below,
                       double* wvar_below, double* tau_dec_below, double* tau_hom_below, double* dtldz_below,
                       double* dqtdz_below, double* tl_above, double* qt_above, double* wvar_above,
                       double* tau_dec_above, double* tau_hom_above, double* dtldz_above, double* dqtdz_above) {
  using cloud_inputs_mod::ent_coef_bm;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;

  const int n = row_length;
  auto X = [n](int i, int k) { return std::size_t(i - 1) + std::size_t(n) * (k - 1); };
  const std::size_t n3 = std::size_t(n) * nlevels;

  std::vector<double> zh_eff(n), sig_tl(n3), sig_qt(n3), len_dec(n3), len_hom(n3);
  double z_rho, ent_frac, w1, w2, tmp;
  int km1, kp1;

  // Effective height of the top of the boundary layer
  for (int i = 1; i <= n; ++i) {
    zh_eff[i - 1] = zh[i - 1] + fmax2(dzh[i - 1], 0.0);
    if (bl_type_7[i - 1] > 0.5) {
      zh_eff[i - 1] = fmax2(zh_eff[i - 1], zhsc[i - 1]);
    }
    if (zhsc[i - 1] > zh_eff[i - 1]) {
      for (int k = 2; k <= nlevels - 1; ++k) {
        if (zh_eff[i - 1] >= z_theta[X(i, k - 1)] && zh_eff[i - 1] < z_theta[X(i, k)]) {
          if (z_theta[X(i, k + 1)] > zhsc[i - 1]) zh_eff[i - 1] = zhsc[i - 1];
        }
      }
    }
  }

  // Length scales and gradients
  for (int k = 1; k <= nlevels; ++k) {
    km1 = std::max(k - 1, 1);
    kp1 = std::min(k + 1, nlevels);
    for (int i = 1; i <= n; ++i) {
      tmp = std::sqrt(bl_w_var[X(i, k)]);
      len_dec[X(i, k)] = tau_dec_bm[X(i, k)] * tmp;
      len_hom[X(i, k)] = tau_hom_bm[X(i, k)] * tmp;

      tmp = 1.0 / (z_theta[X(i, kp1)] - z_theta[X(i, km1)]);
      sig_tl[X(i, k)] = len_dec[X(i, k)] * ((tl_in[X(i, kp1)] - tl_in[X(i, km1)]) * tmp + g / cp);
      sig_qt[X(i, k)] = len_dec[X(i, k)] * (qt_in[X(i, kp1)] - qt_in[X(i, km1)]) * tmp;
    }
  }

  // Boundary values
  for (int i = 1; i <= n; ++i) {
    tl_below[X(i, 1)] = tl_in[X(i, 1)];
    qt_below[X(i, 1)] = qt_in[X(i, 1)];
    wvar_below[X(i, 1)] = bl_w_var[X(i, 1)];
    tau_dec_below[X(i, 1)] = len_dec[X(i, 1)];
    tau_hom_below[X(i, 1)] = len_hom[X(i, 1)];
    dtldz_below[X(i, 1)] = sig_tl[X(i, 1)];
    dqtdz_below[X(i, 1)] = sig_qt[X(i, 1)];
    tl_above[X(i, nlevels)] = tl_in[X(i, nlevels)];
    qt_above[X(i, nlevels)] = qt_in[X(i, nlevels)];
    wvar_above[X(i, nlevels)] = bl_w_var[X(i, nlevels)];
    tau_dec_above[X(i, nlevels)] = len_dec[X(i, nlevels)];
    tau_hom_above[X(i, nlevels)] = len_hom[X(i, nlevels)];
    dtldz_above[X(i, nlevels)] = sig_tl[X(i, nlevels)];
    dqtdz_above[X(i, nlevels)] = sig_qt[X(i, nlevels)];
  }

  // Entrain from below (upwards), then from above (downwards)
  for (int k = 2; k <= nlevels; ++k) {
    km1 = k - 1;
    for (int i = 1; i <= n; ++i) {
      z_rho = 0.5 * (z_theta[X(i, km1)] + z_theta[X(i, k)]);

      ent_frac = ent_coef_bm * (z_rho - z_theta[X(i, km1)]) / mix_len_bm[X(i, km1)];
      w2 = ent_frac / (1.0 + ent_frac);
      w1 = 1.0 - w2;
      tl_below[X(i, k)] = w1 * tl_below[X(i, km1)] + w2 * tl_in[X(i, km1)];
      qt_below[X(i, k)] = w1 * qt_below[X(i, km1)] + w2 * qt_in[X(i, km1)];
      wvar_below[X(i, k)] = w1 * wvar_below[X(i, km1)] + w2 * bl_w_var[X(i, km1)];
      tau_dec_below[X(i, k)] = w1 * tau_dec_below[X(i, km1)] + w2 * len_dec[X(i, km1)];
      tau_hom_below[X(i, k)] = w1 * tau_hom_below[X(i, km1)] + w2 * len_hom[X(i, km1)];
      dtldz_below[X(i, k)] = w1 * dtldz_below[X(i, km1)] + w2 * sig_tl[X(i, km1)];
      dqtdz_below[X(i, k)] = w1 * dqtdz_below[X(i, km1)] + w2 * sig_qt[X(i, km1)];

      tl_below[X(i, k)] = tl_below[X(i, k)] - g / cp * (z_theta[X(i, k)] - z_theta[X(i, km1)]);

      ent_frac = ent_coef_bm * (z_theta[X(i, k)] - z_rho) / mix_len_bm[X(i, k)];
      w2 = ent_frac / (1.0 + ent_frac);
      w1 = 1.0 - w2;
      tl_below[X(i, k)] = w1 * tl_below[X(i, k)] + w2 * tl_in[X(i, k)];
      qt_below[X(i, k)] = w1 * qt_below[X(i, k)] + w2 * qt_in[X(i, k)];
      wvar_below[X(i, k)] = w1 * wvar_below[X(i, k)] + w2 * bl_w_var[X(i, k)];
      tau_dec_below[X(i, k)] = w1 * tau_dec_below[X(i, k)] + w2 * len_dec[X(i, k)];
      tau_hom_below[X(i, k)] = w1 * tau_hom_below[X(i, k)] + w2 * len_hom[X(i, k)];
      dtldz_below[X(i, k)] = w1 * dtldz_below[X(i, k)] + w2 * sig_tl[X(i, k)];
      dqtdz_below[X(i, k)] = w1 * dqtdz_below[X(i, k)] + w2 * sig_qt[X(i, k)];
    }
    for (int i = 1; i <= n; ++i) {
      if (zh_eff[i - 1] >= z_theta[X(i, km1)] && zh_eff[i - 1] < z_theta[X(i, k)]) {
        z_rho = 0.5 * (z_theta[X(i, km1)] + z_theta[X(i, k)]);

        w2 = (zh_eff[i - 1] - z_theta[X(i, km1)]) / (z_theta[X(i, k)] - z_theta[X(i, km1)]);
        w1 = 1.0 - w2;
        tl_below[X(i, k)] = w1 * tl_in[X(i, km1)] +
                            w2 * (tl_in[X(i, k)] + g / cp * (z_theta[X(i, k)] - z_theta[X(i, km1)]));
        qt_below[X(i, k)] = w1 * qt_in[X(i, km1)] + w2 * qt_in[X(i, k)];
        wvar_below[X(i, k)] = w1 * bl_w_var[X(i, km1)] + w2 * bl_w_var[X(i, k)];
        tau_dec_below[X(i, k)] = w1 * len_dec[X(i, km1)] + w2 * len_dec[X(i, k)];
        tau_hom_below[X(i, k)] = w1 * len_hom[X(i, km1)] + w2 * len_hom[X(i, k)];
        dtldz_below[X(i, k)] = w1 * sig_tl[X(i, km1)] + w2 * sig_tl[X(i, k)];
        dqtdz_below[X(i, k)] = w1 * sig_qt[X(i, km1)] + w2 * sig_qt[X(i, k)];

        if (zh_eff[i - 1] < z_rho) {
          ent_frac = ent_coef_bm * (z_rho - zh_eff[i - 1]) / mix_len_bm[X(i, km1)];
          w2 = ent_frac / (1.0 + ent_frac);
          w1 = 1.0 - w2;
          tl_below[X(i, k)] = w1 * tl_below[X(i, k)] + w2 * tl_in[X(i, km1)];
          qt_below[X(i, k)] = w1 * qt_below[X(i, k)] + w2 * qt_in[X(i, km1)];
          wvar_below[X(i, k)] = w1 * wvar_below[X(i, k)] + w2 * bl_w_var[X(i, km1)];
          tau_dec_below[X(i, k)] = w1 * tau_dec_below[X(i, k)] + w2 * len_dec[X(i, km1)];
          tau_hom_below[X(i, k)] = w1 * tau_hom_below[X(i, k)] + w2 * len_hom[X(i, km1)];
          dtldz_below[X(i, k)] = w1 * dtldz_below[X(i, k)] + w2 * sig_tl[X(i, km1)];
          dqtdz_below[X(i, k)] = w1 * dqtdz_below[X(i, k)] + w2 * sig_qt[X(i, km1)];
        }

        tl_below[X(i, k)] = tl_below[X(i, k)] - g / cp * (z_theta[X(i, k)] - z_theta[X(i, km1)]);

        ent_frac = ent_coef_bm * (z_theta[X(i, k)] - fmax2(zh_eff[i - 1], z_rho)) / mix_len_bm[X(i, k)];
        w2 = ent_frac / (1.0 + ent_frac);
        w1 = 1.0 - w2;
        tl_below[X(i, k)] = w1 * tl_below[X(i, k)] + w2 * tl_in[X(i, k)];
        qt_below[X(i, k)] = w1 * qt_below[X(i, k)] + w2 * qt_in[X(i, k)];
        wvar_below[X(i, k)] = w1 * wvar_below[X(i, k)] + w2 * bl_w_var[X(i, k)];
        tau_dec_below[X(i, k)] = w1 * tau_dec_below[X(i, k)] + w2 * len_dec[X(i, k)];
        tau_hom_below[X(i, k)] = w1 * tau_hom_below[X(i, k)] + w2 * len_hom[X(i, k)];
        dtldz_below[X(i, k)] = w1 * dtldz_below[X(i, k)] + w2 * sig_tl[X(i, k)];
        dqtdz_below[X(i, k)] = w1 * dqtdz_below[X(i, k)] + w2 * sig_qt[X(i, k)];
      }
    }
  }

  for (int k = nlevels - 1; k >= 1; --k) {
    kp1 = k + 1;
    for (int i = 1; i <= n; ++i) {
      z_rho = 0.5 * (z_theta[X(i, k)] + z_theta[X(i, kp1)]);

      ent_frac = ent_coef_bm * (z_theta[X(i, kp1)] - z_rho) / mix_len_bm[X(i, kp1)];
      w2 = ent_frac / (1.0 + ent_frac);
      w1 = 1.0 - w2;
      tl_above[X(i, k)] = w1 * tl_above[X(i, kp1)] + w2 * tl_in[X(i, kp1)];
      qt_above[X(i, k)] = w1 * qt_above[X(i, kp1)] + w2 * qt_in[X(i, kp1)];
      wvar_above[X(i, k)] = w1 * wvar_above[X(i, kp1)] + w2 * bl_w_var[X(i, kp1)];
      tau_dec_above[X(i, k)] = w1 * tau_dec_above[X(i, kp1)] + w2 * len_dec[X(i, kp1)];
      tau_hom_above[X(i, k)] = w1 * tau_hom_above[X(i, kp1)] + w2 * len_hom[X(i, kp1)];
      dtldz_above[X(i, k)] = w1 * dtldz_above[X(i, kp1)] + w2 * sig_tl[X(i, kp1)];
      dqtdz_above[X(i, k)] = w1 * dqtdz_above[X(i, kp1)] + w2 * sig_qt[X(i, kp1)];

      tl_above[X(i, k)] = tl_above[X(i, k)] + g / cp * (z_theta[X(i, kp1)] - z_theta[X(i, k)]);

      ent_frac = ent_coef_bm * (z_rho - z_theta[X(i, k)]) / mix_len_bm[X(i, k)];
      w2 = ent_frac / (1.0 + ent_frac);
      w1 = 1.0 - w2;
      tl_above[X(i, k)] = w1 * tl_above[X(i, k)] + w2 * tl_in[X(i, k)];
      qt_above[X(i, k)] = w1 * qt_above[X(i, k)] + w2 * qt_in[X(i, k)];
      wvar_above[X(i, k)] = w1 * wvar_above[X(i, k)] + w2 * bl_w_var[X(i, k)];
      tau_dec_above[X(i, k)] = w1 * tau_dec_above[X(i, k)] + w2 * len_dec[X(i, k)];
      tau_hom_above[X(i, k)] = w1 * tau_hom_above[X(i, k)] + w2 * len_hom[X(i, k)];
      dtldz_above[X(i, k)] = w1 * dtldz_above[X(i, k)] + w2 * sig_tl[X(i, k)];
      dqtdz_above[X(i, k)] = w1 * dqtdz_above[X(i, k)] + w2 * sig_qt[X(i, k)];
    }
  }

  // Convert gradients back and the length scales to times
  for (int k = 1; k <= nlevels; ++k) {
    for (int i = 1; i <= n; ++i) {
      tmp = 1.0 / tau_dec_below[X(i, k)];
      dtldz_below[X(i, k)] = dtldz_below[X(i, k)] * tmp - g / cp;
      dqtdz_below[X(i, k)] = dqtdz_below[X(i, k)] * tmp;
      tmp = 1.0 / tau_dec_above[X(i, k)];
      dtldz_above[X(i, k)] = dtldz_above[X(i, k)] * tmp - g / cp;
      dqtdz_above[X(i, k)] = dqtdz_above[X(i, k)] * tmp;
      tmp = 1.0 / std::sqrt(wvar_below[X(i, k)]);
      tau_dec_below[X(i, k)] = tau_dec_below[X(i, k)] * tmp;
      tau_hom_below[X(i, k)] = tau_hom_below[X(i, k)] * tmp;
      tmp = 1.0 / std::sqrt(wvar_above[X(i, k)]);
      tau_dec_above[X(i, k)] = tau_dec_above[X(i, k)] * tmp;
      tau_hom_above[X(i, k)] = tau_hom_above[X(i, k)] * tmp;
    }
  }

  // Ensure the in-layer values lie between the below and above values
  for (int k = 1; k <= nlevels; ++k) {
    for (int i = 1; i <= n; ++i) {
      const std::size_t x = X(i, k);
      if (tl_above[x] > tl_below[x]) {
        if (tl_in[x] > 0.5 * (tl_below[x] + tl_above[x])) {
          tl_above[x] = fmax2(tl_above[x], tl_in[x] + 0.01 * (tl_in[x] - tl_below[x]));
        } else {
          tl_below[x] = fmin2(tl_below[x], tl_in[x] - 0.01 * (tl_above[x] - tl_in[x]));
        }
      } else {
        if (tl_in[x] > 0.5 * (tl_below[x] + tl_above[x])) {
          tl_below[x] = fmax2(tl_below[x], tl_in[x] + 0.01 * (tl_in[x] - tl_above[x]));
        } else {
          tl_above[x] = fmin2(tl_above[x], tl_in[x] - 0.01 * (tl_below[x] - tl_in[x]));
        }
      }
      if (qt_above[x] > qt_below[x]) {
        if (qt_in[x] > 0.5 * (qt_below[x] + qt_above[x])) {
          qt_above[x] = fmax2(qt_above[x], qt_in[x] + 0.01 * (qt_in[x] - qt_below[x]));
        } else {
          qt_below[x] = fmin2(qt_below[x], qt_in[x] - 0.01 * (qt_above[x] - qt_in[x]));
        }
      } else {
        if (qt_in[x] > 0.5 * (qt_below[x] + qt_above[x])) {
          qt_below[x] = fmax2(qt_below[x], qt_in[x] + 0.01 * (qt_in[x] - qt_above[x]));
        } else {
          qt_above[x] = fmin2(qt_above[x], qt_in[x] - 0.01 * (qt_below[x] - qt_in[x]));
        }
      }
    }
  }
}

}  // namespace lfric::physics
