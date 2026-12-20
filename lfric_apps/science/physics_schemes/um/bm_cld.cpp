// bm_cld (UM large_scale_cloud/bm_cld.f90): bimodal cloud scheme, cloud properties at the points to initiate.
#include "science/physics_schemes/um/bm_cld.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void bm_cld(int row_length, const double* p_l, const double* qsl_l, const double* qsi_l, const double* q_l,
            const double* t_l, const double* inv_thm_l, const double* tdc_l, const double* inv_tmp_l,
            const double* wvar_l, const double* dtldz_l, const double* dqtdz_l, const double* ql_mean, double* qcl_f,
            const double* qcf_f, double* cfl_f, double* cff_f, double* cf_f, double* cfl_max, double* q_f,
            double* t_f, double* sskew, double* svar_turb, double* svar_bm, const int* indx, int points,
            bool l_mixing_ratio) {
  using namespace cloud_inputs_mod;
  using namespace pc2_constants_mod;
  using conversions_mod::pi;
  using planet_constants_mod::cp;
  using planet_constants_mod::g;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  using water_constants_mod::lf;

  const bool l_pc2_cld = (i_cld_vn == pc2_constants_mod::i_cld_pc2);  // else the bimodal scheme: ice cloud fraction diagnosed here

  const int n_rl = row_length;
  auto L = [n_rl](int ii, int kk) { return std::size_t(ii - 1) + std::size_t(n_rl) * (kk - 1); };  // (ii,1,kk)

  constexpr double wtn = 0.75;
  constexpr double mph_overlap = 0.05;
  const double snan = std::numeric_limits<double>::signaling_NaN();

  // Locals (uninitialised until set: signalling NaN, 31173)
  double al[4], alphal[4], alphai[4], wgt[4], cfl[4], cff[4], cf[4], qcl[4], sigk[4], phik[4], sgllay[4],
      sgilay[4], muelay[4], mullay[4], dqsat[4], max_qcl[4];
  for (int k = 0; k < 4; ++k)
    al[k] = alphal[k] = alphai[k] = wgt[k] = cfl[k] = cff[k] = cf[k] = qcl[k] = sigk[k] = phik[k] = sgllay[k] =
        sgilay[k] = muelay[k] = mullay[k] = dqsat[k] = max_qcl[k] = snan;
  double sigma2, phi, qsl, qsi, mixph, cflmix, qclmix, muedq, bsf, erflay, tmp;
  (void)bsf;
  int idn = 31173, iup = 31173;

  // p(points,3), t(points,3), alphal_nm1(points,3), alphai_nm1(points,3)
  auto P = [points](int i, int kk) { return std::size_t(i - 1) + std::size_t(points) * (kk - 1); };
  std::vector<double> p(std::size_t(points) * 3, snan), t(std::size_t(points) * 3, snan),
      alphal_nm1(std::size_t(points) * 3, snan), alphai_nm1(std::size_t(points) * 3, snan);

  double erf_fac, exp_fac, min_mph;

  const double alphl = repsilon * lc / r;
  const double alphi = repsilon * (lc + lf) / r;

  // (2.0/pi)**(0.5), 2.0**0.5 and 6.0**0.5 are constant expressions: gfortran folds them (correctly rounded).
  const double sq2rp = std::sqrt(2.0 / pi);
  const double sq2 = std::sqrt(2.0);
  const double sq6 = std::sqrt(6.0);
  const int its = 5;

  if (l_bm_tweaks) {
    erf_fac = 1.0 / std::erf(max_sigmas / sq2);
    exp_fac = std::exp(-0.5 * max_sigmas * max_sigmas);
  } else {
    erf_fac = 1.0;
    exp_fac = 0.0;
  }

  for (int i = 1; i <= points; ++i) {
    const int ii = indx[i - 1];
    const std::size_t i2 = std::size_t(ii - 1);  // (ii,ij)

    for (int n = 1; n <= its; ++n) {
      int tlog = 0;

      if (n < 2) {
        // Initial values of alphal and alphai, from the saturation values at the layer temperatures
        const double tmin = fmin2(fmin2(t_l[L(ii, 1)], t_l[L(ii, 2)]), t_l[L(ii, 3)]);
        if (tmin < bm_tiny) {
          idn = 2;
          iup = 2;
        } else {
          idn = 1;
          iup = 3;
        }

        for (int kk = idn; kk <= iup; ++kk) {
          if (t_l[L(ii, kk)] > bm_tiny) {
            alphal[kk] = alphl * qsl_l[L(ii, kk)] / (t_l[L(ii, kk)] * t_l[L(ii, kk)]);
          } else {
            alphal[kk] = 1.0;
          }
          alphal_nm1[P(i, kk)] = alphal[kk];

          if (t_l[L(ii, kk)] > bm_tiny && qcf_f[i2] > 0.0) {
            alphai[kk] = alphi * qsi_l[L(ii, kk)] / (t_l[L(ii, kk)] * t_l[L(ii, kk)]);
          } else {
            alphai[kk] = 1.0;
          }
          alphai_nm1[P(i, kk)] = alphai[kk];
        }
      } else {
        // Iterate: alphal from the finite difference of qsat with the new temperature
        for (int kk = idn; kk <= iup; ++kk) {
          if (t[P(i, kk)] > t_l[L(ii, kk)]) {
            if (l_mixing_ratio) {
              qsat_wat_mix(&qsl, &t[P(i, kk)], &p[P(i, kk)], 1);
            } else {
              qsat_wat(&qsl, &t[P(i, kk)], &p[P(i, kk)], 1);
            }
            alphal[kk] = (qsl - qsl_l[L(ii, kk)]) / (t[P(i, kk)] - t_l[L(ii, kk)]);
            alphal[kk] = wtn * alphal[kk] + (1.0 - wtn) * alphal_nm1[P(i, kk)];
            alphal_nm1[P(i, kk)] = alphal[kk];
            tlog = 1;
            if (qcf_f[i2] > 0.0) {
              if (l_mixing_ratio) {
                qsat_mix(&qsi, &t[P(i, kk)], &p[P(i, kk)], 1);
              } else {
                qsat(&qsi, &t[P(i, kk)], &p[P(i, kk)], 1);
              }
              alphai[kk] = (qsi - qsi_l[L(ii, kk)]) / (t[P(i, kk)] - t_l[L(ii, kk)]);
              alphai[kk] = wtn * alphai[kk] + (1.0 - wtn) * alphai_nm1[P(i, kk)];
              alphai_nm1[P(i, kk)] = alphai[kk];
            } else {
              alphai[kk] = alphai_nm1[P(i, kk)];
            }
          } else {
            alphal[kk] = alphal_nm1[P(i, kk)];
            alphai[kk] = alphai_nm1[P(i, kk)];
          }
        }
      }

      if ((n < 2) || (tlog > 0)) {
        for (int kk = idn; kk <= iup; ++kk) {
          al[kk] = 1.0 / (1.0 + (lcrcp * alphal[kk]));
          mullay[kk] = al[kk] * (q_l[L(ii, kk)] - qsl_l[L(ii, kk)]);
          muelay[kk] = al[kk] * (q_l[L(ii, kk)] - qsi_l[L(ii, kk)]) *
                       (inv_thm_l[L(ii, kk)] / (inv_thm_l[L(ii, kk)] + inv_tmp_l[L(ii, kk)]));
          if (l_bm_sigma_s_grad) {
            sgllay[kk] = al[kk] * std::fabs(alphal[kk] * (g / cp + dtldz_l[L(ii, kk)]) - dqtdz_l[L(ii, kk)]) *
                         turb_var_fac_bm *
                         std::sqrt(0.5 * wvar_l[L(ii, kk)] * tdc_l[L(ii, kk)] / inv_thm_l[L(ii, kk)]);
            sgilay[kk] = al[kk] * std::fabs(alphai[kk] * (g / cp + dtldz_l[L(ii, kk)]) - dqtdz_l[L(ii, kk)]) *
                         turb_var_fac_bm *
                         std::sqrt(0.5 * wvar_l[L(ii, kk)] * tdc_l[L(ii, kk)] /
                                   (inv_tmp_l[L(ii, kk)] + inv_thm_l[L(ii, kk)]));
          } else {
            sgllay[kk] = al[kk] * alphal[kk] * g / cp * turb_var_fac_bm *
                         std::sqrt(0.5 * wvar_l[L(ii, kk)] * tdc_l[L(ii, kk)] / inv_thm_l[L(ii, kk)]);
            sgilay[kk] = al[kk] * alphai[kk] * g / cp * turb_var_fac_bm *
                         std::sqrt(0.5 * wvar_l[L(ii, kk)] * tdc_l[L(ii, kk)] /
                                   (inv_tmp_l[L(ii, kk)] + inv_thm_l[L(ii, kk)]));
          }
          dqsat[kk] = al[kk] * (qsl_l[L(ii, kk)] - qsi_l[L(ii, kk)]);

          if (l_bm_tweaks) {
            tmp = min_sigx_fac * fmax2(ql_mean[i2] - q_l[L(ii, kk)], 0.0);
            sgllay[kk] = fmax2(sgllay[kk],
                               fmax2(0.01 * al[kk] * qsl_l[L(ii, kk)] / max_sigmas,
                                     al[kk] * qsl_l[L(ii, kk)] * min_sigx_ft * tmp / (tmp + qsl_l[L(ii, kk)])));
            sgilay[kk] = fmax2(sgilay[kk],
                               fmax2(0.01 * al[kk] * qsi_l[L(ii, kk)] / max_sigmas,
                                     al[kk] * qsi_l[L(ii, kk)] * min_sigx_ft * tmp / (tmp + qsi_l[L(ii, kk)])));
          }
        }

        const int ikk = 2;

        for (int k = 1; k <= 3; ++k) cff[k] = cfl[k] = cf[k] = qcl[k] = sigk[k] = phik[k] = 0.0;

        if (idn < iup) {
          wgt[iup] = (mullay[ikk] - mullay[idn]) / (mullay[iup] - mullay[idn]);
          wgt[ikk] = 0.0;
          wgt[idn] = 1.0 - wgt[iup];
        } else {
          wgt[1] = 0.0;
          wgt[ikk] = 1.0;
          wgt[3] = 0.0;
        }

        if (wgt[1] <= 0.0 || wgt[3] <= 0.0 || wgt[1] >= 1.0 || wgt[3] >= 1.0) {
          idn = ikk;
          iup = ikk;
          wgt[1] = 0.0;
          wgt[ikk] = 1.0;
          wgt[3] = 0.0;
        }

        for (int kk = idn; kk <= iup; ++kk) max_qcl[kk] = q_l[L(ii, kk)] * 0.95;
        if (l_bm_tweaks) {
          for (int kk = idn; kk <= iup; ++kk) max_qcl[kk] = fmax2(max_qcl[kk], 0.0);
        }

        for (int kk = idn; kk <= iup; ++kk) {
          if ((kk == 2 && (idn == iup || mullay[iup] >= mullay[ikk] || mullay[idn] <= mullay[ikk])) ||
              (kk != 2 && idn < iup && mullay[iup] < mullay[ikk] && mullay[idn] > mullay[ikk])) {
            if (kk == 2) {
              wgt[1] = 0.0;
              wgt[ikk] = 1.0;
              wgt[3] = 0.0;
            }

            // Liquid cloud fraction and condensate from the liquid PDF
            if (mullay[kk] < -max_sigmas * sgllay[kk]) {
              qcl[kk] = 0.0;
            } else if ((mullay[kk] >= -max_sigmas * sgllay[kk]) && (mullay[kk] < max_sigmas * sgllay[kk])) {
              erflay = std::erf(mullay[kk] / (sgllay[kk] * sq2));
              cfl[kk] = 0.5 * (1.0 + erf_fac * erflay);
              qcl[kk] = fmin2(0.5 * (mullay[kk] * (1.0 + erf_fac * erflay) +
                                     erf_fac * sq2rp * sgllay[kk] *
                                         (std::exp(-mullay[kk] * mullay[kk] / (2.0 * sgllay[kk] * sgllay[kk])) -
                                          exp_fac)),
                              max_qcl[kk]);
            } else {
              cfl[kk] = 1.0;
              qcl[kk] = fmin2(mullay[kk], max_qcl[kk]);
            }

            if (cfl[kk] > cfl_max[i2]) {
              cfl_max[i2] = cfl[kk];
            }

            if (qcf_f[i2] > 0.0) {
              if (!l_pc2_cld) {
                const double bsf_ = sq6 * sgllay[kk];
                double qcfrbs;
                if (ice_fraction_method == smith_orig) {
                  qcfrbs = qcf_f[i2] / bsf_;
                } else if (ice_fraction_method == min_liq_overlap) {
                  qcfrbs = fmax2(1.0 - cfl_max[i2], 0.05) * qcf_f[i2] / bsf_;
                } else if (ice_fraction_method == min_liq_overlap_local) {
                  qcfrbs = fmax2(1.0 - cfl[kk], 0.05) * qcf_f[i2] / bsf_;
                } else {
                  qcfrbs = 1.0;
                }
                if (0.0 < qcfrbs && (6.0 * qcfrbs) <= 1.0) {
                  cff[kk] = 0.5 * frpow(6.0 * qcfrbs, 2.0 / 3.0);
                } else if (1.0 < (6.0 * qcfrbs) && qcfrbs < 1.0) {
                  const double phiqcf_ = std::acos(sq2 * 0.75 * (1.0 - qcfrbs));
                  const double cosqcf_ = std::cos((phiqcf_ + (4.0 * pi)) / 3.0);
                  cff[kk] = 1.0 - (4.0 * cosqcf_ * cosqcf_);
                } else if (qcfrbs >= 1.0) {
                  cff[kk] = 1.0;
                }
              } else {
                cff[kk] = cff_f[i2];
              }

              muedq = muelay[kk] - dqsat[kk];

              if (muedq < -max_sigmas * sgilay[kk]) {
                cflmix = 0.0;
                qclmix = 0.0;
              } else if ((muedq >= -max_sigmas * sgilay[kk]) && (muedq < max_sigmas * sgilay[kk])) {
                erflay = std::erf(muedq / (sgilay[kk] * sq2));
                cflmix = 0.5 * (1.0 + erf_fac * erflay);
                qclmix = 0.5 * (muedq * (1.0 + erf_fac * erflay) +
                                erf_fac * sq2rp * sgilay[kk] *
                                    (std::exp(-muedq * muedq / (2.0 * sgilay[kk] * sgilay[kk])) - exp_fac));
              } else {
                cflmix = 1.0;
                qclmix = muedq;
              }

              if (cfl[kk] > 0.0) {
                if (l_bm_tweaks) {
                  min_mph = cfl[kk] - (1.0 - cff[kk]);
                } else {
                  min_mph = cfl[kk] + cff[kk] - 1.0;
                }
                mixph = fmin2(fmax2(fmin2(mph_overlap * cfl[kk], mph_overlap * cff[kk]), min_mph), 1.0);
                qcl[kk] = qcl[kk] * (cfl[kk] - mixph) / cfl[kk] + qclmix * mixph / cfl[kk];
                cfl[kk] = fmin2(fmax2(0.0, cfl[kk] - mixph + (cflmix / cfl[kk]) * mixph), 1.0);
                if (l_bm_tweaks) {
                  min_mph = cfl[kk] - (1.0 - cff[kk]);
                } else {
                  min_mph = cfl[kk] + cff[kk] - 1.0;
                }
                mixph = fmin2(fmax2(fmin2(mph_overlap * cfl[kk], mph_overlap * cff[kk]), min_mph), 1.0);
                cf[kk] = fmin2(fmax2(0.0, cfl[kk] + cff[kk] - mixph), 1.0);
              } else {
                qcl[kk] = 0.0;
                cfl[kk] = 0.0;
                cf[kk] = cff[kk];
              }
            } else {
              cf[kk] = cfl[kk];
            }

            sigk[kk] = frpow(mullay[kk] - mullay[ikk], 2.0) + frpow(sgllay[kk], 2.0);
            phik[kk] = 3.0 * (mullay[kk] - mullay[ikk]) * frpow(sgllay[kk], 2.0) +
                       frpow(mullay[kk] - mullay[ikk], 3.0);
          } else {
            sigk[kk] = 0.0;
            phik[kk] = 0.0;
          }
        }

        // sum(wgt(idn:iup)*x(idn:iup)): left to right from 0
        auto wsum = [&](const double* x) {
          double s = 0.0;
          for (int kk = idn; kk <= iup; ++kk) s = s + wgt[kk] * x[kk];
          return s;
        };
        sigma2 = wsum(sigk);
        phi = wsum(phik);

        cfl_f[i2] = fmin2(wsum(cfl), 1.0);

        qcl_f[i2] = fmin2(wsum(qcl), max_qcl[ikk]);

        if (!l_pc2_cld) {
          cff_f[i2] = fmin2(wsum(cff), 1.0);
          cf_f[i2] = fmin2(wsum(cf), 1.0);
        }

        sskew[i2] = phi / frpow(sigma2, 1.5);
        if (qcf_f[i2] > 0.0) {
          svar_turb[i2] = sgilay[ikk];
        } else {
          svar_turb[i2] = sgllay[ikk];
        }
        svar_bm[i2] = frpow(sigma2, 0.5);

        for (int kk = idn; kk <= iup; ++kk) {
          t[P(i, kk)] = t_l[L(ii, kk)] + lcrcp * qcl[kk];
          p[P(i, kk)] = p_l[i2];
        }

        t_f[i2] = t_l[L(ii, ikk)] + lcrcp * qcl_f[i2];
        q_f[i2] = q_l[L(ii, ikk)] - qcl_f[i2];
      }  // T_if
    }    // Its_do
  }      // Points_do1
}

}  // namespace lfric::physics
