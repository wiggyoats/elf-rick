// bm_ctl (UM large_scale_cloud/bm_ctl.f90), ported bit for bit (all bm_ez_opt options; the mode diagnostics of
// l_calc_diag are not ported).
#include "science/physics_schemes/um/bm_ctl.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/bm_cld.hpp"
#include "science/physics_schemes/um/bm_entrain_parcel.hpp"
#include "science/physics_schemes/um/bm_ez_diagnosis.hpp"
#include "science/physics_schemes/um/bm_ql_mean.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void bm_ctl(int row_length, const double* p_theta_levels, const double* tgrad_bm, const double* bl_w_var,
            const double* tau_dec_bm, const double* tau_hom_bm, const double* tau_mph_bm, const double* z_theta,
            const double* ri_bm, const double* mix_len_bm, const double* zh, const double* zhsc, const double* dzh,
            const double* bl_type_7, int levels, bool l_mixing_ratio, double* t, double* cf, double* q,
            const double* qcf, double* qcl, double* cfl, double* cff, double* sskew, double* svar_turb,
            double* svar_bm, double* entzone, bool l_calc_diag) {
  using namespace cloud_inputs_mod;
  using namespace pc2_constants_mod;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::kappa;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  (void)entzone;

  if (l_calc_diag) throw std::runtime_error("bm_ctl: l_calc_diag (mode diagnostics) not ported");
  if (!l_mixing_ratio) throw std::runtime_error("bm_ctl: l_mixing_ratio false not ported");

  const int n = row_length;
  auto ix = [n](int i, int k) { return std::size_t(i - 1) + std::size_t(n) * (k - 1); };
  const std::size_t n3 = std::size_t(n) * levels;

  std::vector<int> kez_inv(n3), kez_top(n3), kez_bottom(n3);
  std::vector<double> q_in(n3), t_in(n3), ql_mean(n3), cfl_max(n);

  auto lx = [n](int i, int kk) { return std::size_t(i - 1) + std::size_t(n) * (kk - 1); };
  const std::size_t n_lay = std::size_t(n) * 3;
  std::vector<double> qsl_lay(n_lay), qsi_lay(n_lay), ql_lay(n_lay), tl_lay(n_lay), wvar_lay(n_lay), tdc_lay(n_lay),
      inv_thm_lay(n_lay), inv_tmp_lay(n_lay), svar_ini(n_lay), dtldz_lay(n_lay), dqtdz_lay(n_lay), sigx(n_lay);
  std::vector<double> qnx(n), qsl_v(n), qsi_v(n);
  std::vector<char> lcld(n), l_set_modes(n);

  double alphal, mux, alx, tlx, qsl, tmp;
  int kk, km1, kp1, kkm1, kkp1;

  const double alphl = repsilon * lc / r;

  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= n; ++i) {
      q_in[ix(i, k)] = q[ix(i, k)];
      t_in[ix(i, k)] = t[ix(i, k)];
    }

  bm_ql_mean(n, levels, q_in.data(), p_theta_levels, ql_mean.data());

  std::vector<double> tl_above(n3), qt_above(n3), tau_dec_above(n3), tau_hom_above(n3), wvar_above(n3),
      dtldz_above(n3), dqtdz_above(n3), tl_below(n3), qt_below(n3), tau_dec_below(n3), tau_hom_below(n3),
      wvar_below(n3), dtldz_below(n3), dqtdz_below(n3);

  if (i_bm_ez_opt == i_bm_ez_orig || i_bm_ez_opt == i_bm_ez_subcrit) {
    bm_ez_diagnosis(n, p_theta_levels, tgrad_bm, z_theta, ri_bm, zh, zhsc, dzh, bl_type_7, levels, t_in.data(),
                    q_in.data(), l_mixing_ratio, kez_inv.data(), kez_bottom.data(), kez_top.data());
  } else if (i_bm_ez_opt == i_bm_ez_entpar) {
    bm_entrain_parcel(n, levels, zh, zhsc, dzh, bl_type_7, z_theta, bl_w_var, tau_dec_bm, tau_hom_bm, mix_len_bm,
                      t_in.data(), q_in.data(), tl_below.data(), qt_below.data(), wvar_below.data(),
                      tau_dec_below.data(), tau_hom_below.data(), dtldz_below.data(), dqtdz_below.data(),
                      tl_above.data(), qt_above.data(), wvar_above.data(), tau_dec_above.data(),
                      tau_hom_above.data(), dtldz_above.data(), dqtdz_above.data());
  }

  if (ice_fraction_method == cloud_top_temp)
    throw std::runtime_error("bm_ctl: ice_fraction_method = 2 (cloud_top_temp) is not implemented");

  for (int k = 1; k <= levels; ++k)
    for (int i = 1; i <= n; ++i) {
      qcl[ix(i, k)] = 0.0;
      cfl[ix(i, k)] = 0.0;
      cff[ix(i, k)] = 0.0;
      cf[ix(i, k)] = 0.0;
      sskew[ix(i, k)] = 0.0;
      svar_bm[ix(i, k)] = 0.0;
    }
  for (int i = 1; i <= n; ++i) cfl_max[i - 1] = 0.0;

  for (int k = levels; k >= 1; --k) {  // this loop needs to work downwards for the calculation of cfl_max
    km1 = std::max(k - 1, 1);
    kp1 = std::min(k + 1, levels);

    for (int i = 1; i <= n; ++i) {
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

      tl_lay[lx(i, 2)] = t_in[ix(i, k)];
      ql_lay[lx(i, 2)] = q_in[ix(i, k)];
      tdc_lay[lx(i, 2)] = fmax2(tau_dec_bm[ix(i, k)], bm_tiny);
      inv_thm_lay[lx(i, 2)] = 1.0 / fmax2(tau_hom_bm[ix(i, k)], bm_tiny);
      inv_tmp_lay[lx(i, 2)] = 1.0 / fmax2(tau_mph_bm[ix(i, k)], bm_tiny);
      wvar_lay[lx(i, 2)] = fmax2(bl_w_var[ix(i, k)], bm_tiny);
      dtldz_lay[lx(i, 2)] = (t_in[ix(i, kp1)] - t_in[ix(i, km1)]) / (z_theta[ix(i, kp1)] - z_theta[ix(i, km1)]);
      dqtdz_lay[lx(i, 2)] = (q_in[ix(i, kp1)] - q_in[ix(i, km1)]) / (z_theta[ix(i, kp1)] - z_theta[ix(i, km1)]);
      svar_ini[lx(i, 2)] =
          fmax2((0.5 * bl_w_var[ix(i, k)] * tau_dec_bm[ix(i, k)]) / (1.0 / tau_hom_bm[ix(i, k)]), bm_tiny);
    }

    for (int i = 1; i <= n; ++i) {
      qsat_wat_mix(&qsl_v[i - 1], &t_in[ix(i, k)], &p_theta_levels[ix(i, k)], 1);
      qsat_mix(&qsi_v[i - 1], &t_in[ix(i, k)], &p_theta_levels[ix(i, k)], 1);
    }

    for (int i = 1; i <= n; ++i) {
      qsl_lay[lx(i, 2)] = qsl_v[i - 1];
      qsi_lay[lx(i, 2)] = qsi_v[i - 1];

      alphal = alphl * qsl_v[i - 1] / (t_in[ix(i, k)] * t_in[ix(i, k)]);
      alx = 1.0 / (1.0 + (lcrcp * alphal));

      if (l_bm_sigma_s_grad) {
        sigx[lx(i, 2)] = alx * std::sqrt(svar_ini[lx(i, 2)]) *
                         std::fabs(alphal * (g / cp + dtldz_lay[lx(i, 2)]) - dqtdz_lay[lx(i, 2)]) * turb_var_fac_bm;
      } else {
        sigx[lx(i, 2)] = alx * std::sqrt(svar_ini[lx(i, 2)]) * alphal * g / cp * turb_var_fac_bm;
      }

      tmp = min_sigx_fac * fmax2(ql_mean[ix(i, k)] - ql_lay[lx(i, 2)], 0.0);
      sigx[lx(i, 2)] = fmax2(sigx[lx(i, 2)],
                             fmax2(0.01 * alx * qsl_v[i - 1] / max_sigmas,
                                   alx * qsl_v[i - 1] * min_sigx_ft * tmp / (tmp + qsl_v[i - 1])));

      mux = alx * (q_in[ix(i, k)] - qsl_v[i - 1]);
      qnx[i - 1] = mux / (max_sigmas * sigx[lx(i, 2)]);

      svar_turb[ix(i, k)] = sigx[lx(i, 2)];
    }

    if (i_bm_ez_opt == i_bm_ez_entpar) {
      for (int i = 1; i <= n; ++i) {
        l_set_modes[i - 1] = mix_len_bm[ix(i, k)] > 0.0001 * (z_theta[ix(i, kp1)] - z_theta[ix(i, km1)]);
        if (l_set_modes[i - 1]) {
          tlx = tl_above[ix(i, k)];
          qsat_wat_mix(&qsl_lay[lx(i, 3)], &tlx, &p_theta_levels[ix(i, k)], 1);
          qsat_mix(&qsi_lay[lx(i, 3)], &tlx, &p_theta_levels[ix(i, k)], 1);
          tl_lay[lx(i, 3)] = tlx;
          ql_lay[lx(i, 3)] = qt_above[ix(i, k)];
          wvar_lay[lx(i, 3)] = fmax2(wvar_above[ix(i, k)], bm_tiny);
          tdc_lay[lx(i, 3)] = fmax2(tau_dec_above[ix(i, k)], bm_tiny);
          inv_thm_lay[lx(i, 3)] = 1.0 / fmax2(tau_hom_above[ix(i, k)], bm_tiny);
          dtldz_lay[lx(i, 3)] = dtldz_above[ix(i, k)];
          dqtdz_lay[lx(i, 3)] = dqtdz_above[ix(i, k)];
          svar_ini[lx(i, 3)] =
              fmax2((0.5 * wvar_above[ix(i, k)] * tau_dec_above[ix(i, k)]) / (1.0 / tau_hom_above[ix(i, k)]),
                    bm_tiny);
          tlx = tl_below[ix(i, k)];
          qsat_wat_mix(&qsl_lay[lx(i, 1)], &tlx, &p_theta_levels[ix(i, k)], 1);
          qsat_mix(&qsi_lay[lx(i, 1)], &tlx, &p_theta_levels[ix(i, k)], 1);
          tl_lay[lx(i, 1)] = tlx;
          ql_lay[lx(i, 1)] = qt_below[ix(i, k)];
          wvar_lay[lx(i, 1)] = fmax2(wvar_below[ix(i, k)], bm_tiny);
          tdc_lay[lx(i, 1)] = fmax2(tau_dec_below[ix(i, k)], bm_tiny);
          inv_thm_lay[lx(i, 1)] = 1.0 / fmax2(tau_hom_below[ix(i, k)], bm_tiny);
          dtldz_lay[lx(i, 1)] = dtldz_below[ix(i, k)];
          dqtdz_lay[lx(i, 1)] = dqtdz_below[ix(i, k)];
          svar_ini[lx(i, 1)] =
              fmax2((0.5 * wvar_below[ix(i, k)] * tau_dec_below[ix(i, k)]) / (1.0 / tau_hom_below[ix(i, k)]),
                    bm_tiny);
        }
      }
    } else {
      for (int i = 1; i <= n; ++i) {
        l_set_modes[i - 1] = (k > 2) && (k < levels - 2) && (kez_inv[ix(i, k)] > 1) &&
                             (kez_bottom[ix(i, kez_inv[ix(i, k)])] < k);

        if (l_set_modes[i - 1]) {
          kk = kez_top[ix(i, kez_inv[ix(i, k)])];

          tlx = t_in[ix(i, kk)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, kk)], kappa);
          qsat_wat_mix(&qsl_lay[lx(i, 3)], &tlx, &p_theta_levels[ix(i, k)], 1);
          qsat_mix(&qsi_lay[lx(i, 3)], &tlx, &p_theta_levels[ix(i, k)], 1);

          tl_lay[lx(i, 3)] = tlx;
          ql_lay[lx(i, 3)] = q_in[ix(i, kk)];
          wvar_lay[lx(i, 3)] = fmax2(bl_w_var[ix(i, kk)], bm_tiny);
          tdc_lay[lx(i, 3)] = fmax2(tau_dec_bm[ix(i, kk)], bm_tiny);
          inv_thm_lay[lx(i, 3)] = 1.0 / fmax2(tau_hom_bm[ix(i, kk)], bm_tiny);

          kkm1 = std::max(kk - 1, 1);
          kkp1 = std::min(kk + 1, levels);
          dtldz_lay[lx(i, 3)] = (t_in[ix(i, kkp1)] - t_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
          dqtdz_lay[lx(i, 3)] = (q_in[ix(i, kkp1)] - q_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
          svar_ini[lx(i, 3)] =
              fmax2((0.5 * bl_w_var[ix(i, kk)] * tau_dec_bm[ix(i, kk)]) / (1.0 / tau_hom_bm[ix(i, kk)]), bm_tiny);

          kk = kez_bottom[ix(i, kez_inv[ix(i, k)])];

          tlx = t_in[ix(i, kk)] * frpow(p_theta_levels[ix(i, k)] / p_theta_levels[ix(i, kk)], kappa);
          qsat_wat_mix(&qsl_lay[lx(i, 1)], &tlx, &p_theta_levels[ix(i, k)], 1);
          qsat_mix(&qsi_lay[lx(i, 1)], &tlx, &p_theta_levels[ix(i, k)], 1);

          tl_lay[lx(i, 1)] = tlx;
          ql_lay[lx(i, 1)] = q_in[ix(i, kk)];
          wvar_lay[lx(i, 1)] = fmax2(bl_w_var[ix(i, kk)], bm_tiny);
          tdc_lay[lx(i, 1)] = fmax2(tau_dec_bm[ix(i, kk)], bm_tiny);
          inv_thm_lay[lx(i, 1)] = 1.0 / fmax2(tau_hom_bm[ix(i, kk)], bm_tiny);

          kkm1 = std::max(kk - 1, 1);
          kkp1 = std::min(kk + 1, levels);
          dtldz_lay[lx(i, 1)] = (t_in[ix(i, kkp1)] - t_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
          dqtdz_lay[lx(i, 1)] = (q_in[ix(i, kkp1)] - q_in[ix(i, kkm1)]) / (z_theta[ix(i, kkp1)] - z_theta[ix(i, kkm1)]);
          svar_ini[lx(i, 1)] =
              fmax2((0.5 * bl_w_var[ix(i, kk)] * tau_dec_bm[ix(i, kk)]) / (1.0 / tau_hom_bm[ix(i, kk)]), bm_tiny);
        }
      }
    }  // (i_bm_ez_opt == i_bm_ez_entpar)

    for (int i = 1; i <= n; ++i) {
      if (l_set_modes[i - 1]) {
        // upper mode (3) then lower mode (1)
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
          qnx[i - 1] = fmax2(qnx[i - 1], mux / (max_sigmas * sigx[lx(i, mode)]));
        }
      }

      lcld[i - 1] = (qnx[i - 1] > -1.0 || qcf[ix(i, k)] > 0.0);
    }

    // l_calc_diag is false (not ported)

    std::vector<int> idx;
    for (int i = 1; i <= n; ++i)
      if (lcld[i - 1]) idx.push_back(i);
    const int qc_points = int(idx.size());

    if (qc_points > 0) {
      bm_cld(n, &p_theta_levels[ix(1, k)], qsl_lay.data(), qsi_lay.data(), ql_lay.data(), tl_lay.data(),
             inv_thm_lay.data(), tdc_lay.data(), inv_tmp_lay.data(), wvar_lay.data(), dtldz_lay.data(),
             dqtdz_lay.data(), &ql_mean[ix(1, k)], &qcl[ix(1, k)], &qcf[ix(1, k)], &cfl[ix(1, k)], &cff[ix(1, k)],
             &cf[ix(1, k)], cfl_max.data(), &q[ix(1, k)], &t[ix(1, k)], &sskew[ix(1, k)], &svar_turb[ix(1, k)],
             &svar_bm[ix(1, k)], idx.data(), qc_points, l_mixing_ratio);
    }
  }  // k loop
}

}  // namespace lfric::physics
