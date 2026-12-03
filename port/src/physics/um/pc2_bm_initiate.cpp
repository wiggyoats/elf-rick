// pc2_bm_initiate (UM large_scale_cloud/pc2_bm_initiate.f90), ported bit for bit
// for the options the BOMEX case uses (bm_ez_opt orig/subcrit; entpar not ported).
#include "physics/um/pc2_bm_initiate.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/um/bm_ez_diagnosis.hpp"
#include "physics/um/bm_ql_mean.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/conversions_mod.hpp"
#include "physics/um/modules/pc2_constants_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/pc2_total_cf.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

void pc2_bm_initiate(int row_length, const double* p_theta_levels, const bool* cumulus, const double* tgrad_bm,
                     const double* bl_w_var, const double* tau_dec_bm, const double* tau_hom_bm,
                     const double* tau_mph_bm, const double* ri_bm, const double* /*mix_len_bm*/, const double* zh,
                     const double* zhsc, const double* dzh, const double* bl_type_7, int nlevels,
                     const double* zlcl_mixed, const double* r_theta_levels, const double* z_theta, double* t,
                     double* /*cf*/, double* cfl, double* cff, double* q, double* qcl, const double* qcf, double* sskew,
                     double* svar_turb, double* svar_bm, bool l_calc_diag, bool l_mixing_ratio) {
  using namespace cloud_inputs_mod;
  using namespace pc2_constants_mod;
  using conversions_mod::zerodegc;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::kappa;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;

  if (l_calc_diag) throw std::runtime_error("pc2_bm_initiate: l_calc_diag (mode diagnostics) not ported");
  if (i_bm_ez_opt == i_bm_ez_entpar) throw std::runtime_error("pc2_bm_initiate: bm_ez_opt entpar not ported");

  const int n = row_length;
  auto ix = [n](int i, int k) { return std::size_t(i - 1) + std::size_t(n) * (k - 1); };
  const std::size_t n3 = std::size_t(n) * nlevels;

  std::vector<int> kez_inv(n3), kez_top(n3), kez_bottom(n3);
  std::vector<double> qt_in(n3), tl_in(n3), qt3d(n3), tl3d(n3), cfl3d(n3), qcl3d(n3), cff3d(n3), qcf3d(n3), cf3d(n3),
      ql_mean(n3), cfl_max(n);

  // (i, kk) layer arrays, kk = 1..3: element at [(i-1) + n*(kk-1)]
  auto lx = [n](int i, int kk) { return std::size_t(i - 1) + std::size_t(n) * (kk - 1); };
  const std::size_t n_lay = std::size_t(n) * 3;
  std::vector<double> qsl_lay(n_lay), qsi_lay(n_lay), ql_lay(n_lay), tl_lay(n_lay), wvar_lay(n_lay), tdc_lay(n_lay),
      inv_thm_lay(n_lay), inv_tmp_lay(n_lay), svar_ini(n_lay), dtldz_lay(n_lay), dqtdz_lay(n_lay), sigx(n_lay);
  std::vector<double> qnx_max(n), qnx_min(n);
  std::vector<char> lqc_max(n), lqc_min(n), l_set_modes(n);

  double alphal, mux, alx, tlx, qsl, qsi, tmp;
  int kk, km1, kp1, kkm1, kkp1;

  const double alphl = repsilon * lc / r;

  for (int k = 1; k <= nlevels; ++k) {
    for (int i = 1; i <= n; ++i) {
      qt_in[ix(i, k)] = q[ix(i, k)] + qcl[ix(i, k)];
      tl_in[ix(i, k)] = t[ix(i, k)] - lcrcp * qcl[ix(i, k)];
      qt3d[ix(i, k)] = q[ix(i, k)] + qcl[ix(i, k)];
      tl3d[ix(i, k)] = t[ix(i, k)] - lcrcp * qcl[ix(i, k)];
      cff3d[ix(i, k)] = cff[ix(i, k)];
      qcf3d[ix(i, k)] = qcf[ix(i, k)];
      cfl3d[ix(i, k)] = 0.0;
      qcl3d[ix(i, k)] = 0.0;
      cf3d[ix(i, k)] = 0.0;
    }
  }

  for (int i = 1; i <= n; ++i) cfl_max[i - 1] = 0.0;

  bm_ql_mean(n, nlevels, qt_in.data(), p_theta_levels, ql_mean.data());

  // select case (i_bm_ez_opt): orig and subcrit
  bm_ez_diagnosis(n, p_theta_levels, tgrad_bm, z_theta, ri_bm, zh, zhsc, dzh, bl_type_7, nlevels, tl_in.data(),
                  qt_in.data(), l_mixing_ratio, kez_inv.data(), kez_bottom.data(), kez_top.data());

  for (int k = nlevels; k >= 1; --k) {  // need to work down for cfl_max
    km1 = std::max(k - 1, 1);
    kp1 = std::min(k + 1, nlevels);

    for (int i = 1; i <= n; ++i) {
      cfl3d[ix(i, k)] = 0.0;
      qcl3d[ix(i, k)] = 0.0;
      sskew[ix(i, k)] = 0.0;
      svar_turb[ix(i, k)] = 0.0;
      svar_bm[ix(i, k)] = 0.0;

      tl_lay[lx(i, 1)] = 0.0;
      ql_lay[lx(i, 1)] = 0.0;
      qsl_lay[lx(i, 1)] = 0.0;
      qsi_lay[lx(i, 1)] = 0.0;
      tdc_lay[lx(i, 1)] = bm_tiny;
      inv_thm_lay[lx(i, 1)] = bm_tiny;
      inv_tmp_lay[lx(i, 1)] = bm_tiny;
      wvar_lay[lx(i, 1)] = bm_tiny;
      dtldz_lay[lx(i, 1)] = 0.0;
      dqtdz_lay[lx(i, 1)] = 0.0;

      tl_lay[lx(i, 3)] = 0.0;
      ql_lay[lx(i, 3)] = 0.0;
      qsl_lay[lx(i, 3)] = 0.0;
      qsi_lay[lx(i, 3)] = 0.0;
      tdc_lay[lx(i, 3)] = bm_tiny;
      inv_thm_lay[lx(i, 3)] = bm_tiny;
      inv_tmp_lay[lx(i, 3)] = bm_tiny;
      wvar_lay[lx(i, 3)] = bm_tiny;
      dtldz_lay[lx(i, 3)] = 0.0;
      dqtdz_lay[lx(i, 3)] = 0.0;

      tl_lay[lx(i, 2)] = tl_in[ix(i, k)];
      ql_lay[lx(i, 2)] = qt_in[ix(i, k)];
      tdc_lay[lx(i, 2)] = fmax2(tau_dec_bm[ix(i, k)], bm_tiny);
      inv_thm_lay[lx(i, 2)] = 1.0 / fmax2(tau_hom_bm[ix(i, k)], bm_tiny);
      inv_tmp_lay[lx(i, 2)] = 1.0 / fmax2(tau_mph_bm[ix(i, k)], bm_tiny);
      wvar_lay[lx(i, 2)] = fmax2(bl_w_var[ix(i, k)], bm_tiny);
      dtldz_lay[lx(i, 2)] = (tl_in[ix(i, kp1)] - tl_in[ix(i, km1)]) / (z_theta[ix(i, kp1)] - z_theta[ix(i, km1)]);
      dqtdz_lay[lx(i, 2)] = (qt_in[ix(i, kp1)] - qt_in[ix(i, km1)]) / (z_theta[ix(i, kp1)] - z_theta[ix(i, km1)]);
      svar_ini[lx(i, 2)] =
          fmax2((0.5 * bl_w_var[ix(i, k)] * tau_dec_bm[ix(i, k)]) / (1.0 / tau_hom_bm[ix(i, k)]), bm_tiny);

      if (l_mixing_ratio) {
        qsat_wat_mix(&qsl, &tl_in[ix(i, k)], &p_theta_levels[ix(i, k)], 1);
        qsat_mix(&qsi, &tl_in[ix(i, k)], &p_theta_levels[ix(i, k)], 1);
      } else {
        throw std::runtime_error("pc2_bm_initiate: l_mixing_ratio false not ported");
      }
      qsl_lay[lx(i, 2)] = qsl;
      qsi_lay[lx(i, 2)] = qsi;

      alphal = alphl * qsl / (tl_in[ix(i, k)] * tl_in[ix(i, k)]);
      alx = 1.0 / (1.0 + (lcrcp * alphal));

      if (l_bm_sigma_s_grad) {
        sigx[lx(i, 2)] = alx * std::sqrt(svar_ini[lx(i, 2)]) *
                         std::fabs(alphal * (g / cp + dtldz_lay[lx(i, 2)]) - dqtdz_lay[lx(i, 2)]) * turb_var_fac_bm;
      } else {
        sigx[lx(i, 2)] = alx * std::sqrt(svar_ini[lx(i, 2)]) * alphal * g / cp * turb_var_fac_bm;
      }

      tmp = min_sigx_fac * fmax2(ql_mean[ix(i, k)] - ql_lay[lx(i, 2)], 0.0);
      sigx[lx(i, 2)] =
          fmax2(sigx[lx(i, 2)], fmax2(0.01 * alx * qsl / max_sigmas, alx * qsl * min_sigx_ft * tmp / (tmp + qsl)));

      mux = alx * (qt_in[ix(i, k)] - qsl);
      qnx_max[i - 1] = mux / (max_sigmas * sigx[lx(i, 2)]);
      qnx_min[i - 1] = mux / (max_sigmas * sigx[lx(i, 2)]);

      svar_turb[ix(i, k)] = sigx[lx(i, 2)];
    }

    // else branch of (i_bm_ez_opt == i_bm_ez_entpar)
    for (int i = 1; i <= n; ++i) {
      l_set_modes[i - 1] = (k > 2) && (k < nlevels - 2) && (kez_inv[ix(i, k)] > 1) &&
                           (kez_bottom[ix(i, kez_inv[ix(i, k)])] < k);

      if (l_set_modes[i - 1]) {
        kk = kez_top[ix(i, kez_inv[ix(i, k)])];

        tlx = tl_in[ix(i, kk)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, kk)], kappa);
        qsat_wat_mix(&qsl_lay[lx(i, 3)], &tlx, &p_theta_levels[ix(i, k)], 1);
        qsat_mix(&qsi_lay[lx(i, 3)], &tlx, &p_theta_levels[ix(i, k)], 1);

        tl_lay[lx(i, 3)] = tlx;
        ql_lay[lx(i, 3)] = qt_in[ix(i, kk)];
        wvar_lay[lx(i, 3)] = fmax2(bl_w_var[ix(i, kk)], bm_tiny);
        tdc_lay[lx(i, 3)] = fmax2(tau_dec_bm[ix(i, kk)], bm_tiny);
        inv_thm_lay[lx(i, 3)] = 1.0 / fmax2(tau_hom_bm[ix(i, kk)], bm_tiny);

        kkm1 = std::max(kk - 1, 1);
        kkp1 = std::min(kk + 1, nlevels);
        dtldz_lay[lx(i, 3)] = (tl_in[ix(i, kkp1)] - tl_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
        dqtdz_lay[lx(i, 3)] = (qt_in[ix(i, kkp1)] - qt_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
        svar_ini[lx(i, 3)] =
            fmax2((0.5 * bl_w_var[ix(i, kk)] * tau_dec_bm[ix(i, kk)]) / (1.0 / tau_hom_bm[ix(i, kk)]), bm_tiny);

        kk = kez_bottom[ix(i, kez_inv[ix(i, k)])];

        tlx = tl_in[ix(i, kk)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, kk)], kappa);
        qsat_wat_mix(&qsl_lay[lx(i, 1)], &tlx, &p_theta_levels[ix(i, k)], 1);
        qsat_mix(&qsi_lay[lx(i, 1)], &tlx, &p_theta_levels[ix(i, k)], 1);

        tl_lay[lx(i, 1)] = tlx;
        ql_lay[lx(i, 1)] = qt_in[ix(i, kk)];
        wvar_lay[lx(i, 1)] = fmax2(bl_w_var[ix(i, kk)], bm_tiny);
        tdc_lay[lx(i, 1)] = fmax2(tau_dec_bm[ix(i, kk)], bm_tiny);
        inv_thm_lay[lx(i, 1)] = 1.0 / fmax2(tau_hom_bm[ix(i, kk)], bm_tiny);

        kkm1 = std::max(kk - 1, 1);
        kkp1 = std::min(kk + 1, nlevels);
        dtldz_lay[lx(i, 1)] = (tl_in[ix(i, kkp1)] - tl_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
        dqtdz_lay[lx(i, 1)] = (qt_in[ix(i, kkp1)] - qt_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
        svar_ini[lx(i, 1)] =
            fmax2((0.5 * bl_w_var[ix(i, kk)] * tau_dec_bm[ix(i, kk)]) / (1.0 / tau_hom_bm[ix(i, kk)]), bm_tiny);
      }
    }

    for (int i = 1; i <= n; ++i) {
      if (l_set_modes[i - 1]) {
        // upper mode (3) and lower mode (1)
        for (int mode = 3; mode >= 1; mode -= 2) {
          qsl = qsl_lay[lx(i, mode)];
          alphal = alphl * qsl / (tl_lay[lx(i, mode)] * tl_lay[lx(i, mode)]);
          alx = 1.0 / (1.0 + (lcrcp * alphal));

          if (l_bm_sigma_s_grad) {
            sigx[lx(i, mode)] =
                alx * std::sqrt(svar_ini[lx(i, mode)]) *
                std::fabs(alphal * (g / cp + dtldz_lay[lx(i, mode)]) - dqtdz_lay[lx(i, mode)]) * turb_var_fac_bm;
          } else {
            sigx[lx(i, mode)] = alx * std::sqrt(svar_ini[lx(i, mode)]) * alphal * g / cp * turb_var_fac_bm;
          }

          tmp = min_sigx_fac * fmax2(ql_mean[ix(i, k)] - ql_lay[lx(i, mode)], 0.0);
          sigx[lx(i, mode)] = fmax2(sigx[lx(i, mode)],
                                    fmax2(0.01 * alx * qsl / max_sigmas, alx * qsl * min_sigx_ft * tmp / (tmp + qsl)));

          inv_tmp_lay[lx(i, mode)] = 1.0 / fmax2(tau_mph_bm[ix(i, k)], bm_tiny);

          mux = alx * (ql_lay[lx(i, mode)] - qsl);
          qnx_max[i - 1] = fmax2(qnx_max[i - 1], mux / (max_sigmas * sigx[lx(i, mode)]));
          qnx_min[i - 1] = fmin2(qnx_min[i - 1], mux / (max_sigmas * sigx[lx(i, mode)]));
        }
      }

      lqc_max[i - 1] = (qnx_max[i - 1] > -1.0);
      lqc_min[i - 1] = (qnx_min[i - 1] < 1.0);
    }

    // l_calc_diag is false (not ported)

    std::vector<int> idx;  // qc points (i)
    if (i_pc2_init_logic == pc2init_logic_simplified) {
      for (int i = 1; i <= n; ++i) {
        if ((cfl[ix(i, k)] < cloud_pc2_tol &&
             (r_theta_levels[std::size_t(i - 1) + std::size_t(n) * k] - r_theta_levels[std::size_t(i - 1)]) >
                 zlcl_mixed[i - 1] &&
             lqc_max[i - 1]) ||
            (cfl[ix(i, k)] > 1.0 - cloud_pc2_tol && lqc_min[i - 1])) {
          idx.push_back(i);
        }
      }
    } else if (i_pc2_init_logic == pc2init_logic_original) {
      for (int i = 1; i <= n; ++i) {
        if ((((!(cfl[ix(i, k)] > 0.0)) || (cfl[ix(i, k)] < 0.05 && t[ix(i, k)] < zerodegc)) && (!cumulus[i - 1]) &&
             (r_theta_levels[std::size_t(i - 1) + std::size_t(n) * k] - r_theta_levels[std::size_t(i - 1)]) >
                 zlcl_mixed[i - 1] &&
             lqc_max[i - 1]) ||
            ((!(cfl[ix(i, k)] < 1.0)) && lqc_min[i - 1])) {
          idx.push_back(i);
        }
      }
    } else if (i_pc2_init_logic >= pc2init_logic_smooth) {
      for (int i = 1; i <= n; ++i) {
        if (lqc_max[i - 1]) idx.push_back(i);
      }
    }

    if (!idx.empty()) {
      // bm_cld never ran in the reference case
      throw std::runtime_error("pc2_bm_initiate: bm_cld (cloud points to initiate) not ported");
    }
  }  // k loop
}

}  // namespace lfric::physics
