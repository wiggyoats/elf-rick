// pc2_homog_plus_turb_mod (UM), bit for bit.
#include "science/physics_schemes/um/pc2_homog_plus_turb.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_total_cf.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

// pc2_homog_plus_turb
void pc2_homog_plus_turb(const double* p_theta_levels, int nlevels, double timestep, double* t, double* cf,
                         double* cfl, double* cff, double* q, double* qcl, const double* dtdt, const double* dqdt,
                         const double* dldt, const double* dpdt, double dbsdtbs0, double dbsdtbs1,
                         bool l_mixing_ratio) {
  using namespace pc2_constants_mod;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  using cloud_inputs_mod::i_pc2_homog_g_method;
  using cloud_inputs_mod::l_fixbug_pc2_mixph;
  using cloud_inputs_mod::l_fixbug_pc2_qcl_incr;
  using science_fixes_mod::l_pc2_homog_turb_q_neg;

  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("pc2_homog_plus_turb: l_wtrac not ported");

  constexpr double b_factor = (pdf_power + 1.0) / (pdf_power + 2.0);
  constexpr double smallp = 1.0e-10;

  double alpha, alpha_p, al, c_1, dbsdtbs, dqcdt, deltal, g_mqc, cfl_to_m, sky_to_m, qc, sd;
  double sde, cfc, s1, s2, cfl1, cfc1, qcl1, sde1, cfl2, cfc2, qcl2, sde2, w1, w2, dqcfac;
  double alpha_lcrcp, cfl_diff, qcl_diff, a_coef, b_coef, c_coef, qsl_new, p2al;
  double qsl_t, qsl_tl, tl;
  double cf_c[1], cfl_c[1], cff_c[1], deltacl_c[1], deltacf_c[1];
  int index_npt = 0;  // index_npt(i,j) (1-based); only one point
  int npt;

  for (int k = 1; k <= nlevels; ++k) {
    const int kk = k - 1;
    npt = 0;
    if (cfl[kk] > cloud_rounding_tol) {
      npt = npt + 1;
      index_npt = npt;
      cfl_c[npt - 1] = cfl[kk];
      cf_c[npt - 1] = cf[kk];
      cff_c[npt - 1] = cff[kk];
    }

    for (int i = 1; i <= npt; ++i) {
      deltacl_c[i - 1] = 0.0;
      deltacf_c[i - 1] = 0.0;
    }

    {
      if (cfl[kk] > cloud_rounding_tol && cfl[kk] < (1.0 - cloud_rounding_tol)) {
        if (l_mixing_ratio)
          qsat_wat_mix(&qsl_t, &t[kk], &p_theta_levels[kk], 1);
        else
          qsat_wat(&qsl_t, &t[kk], &p_theta_levels[kk], 1);

        alpha = repsilon * lc * qsl_t / (r * fipow(t[kk], 2));
        al = 1.0 / (1.0 + lcrcp * alpha);
        alpha_p = -qsl_t / p_theta_levels[kk];

        sd = al * (qsl_t - q[kk]);

        if (i_pc2_homog_g_method == i_pc2_homog_g_cf) {
          if (qcl[kk] > smallp && sd > smallp) {
            cfl_to_m = frpow(cfl[kk], pdf_merge_power);
            sky_to_m = frpow((1.0 - cfl[kk]), pdf_merge_power);

            g_mqc = b_factor * (cfl_to_m * fipow((1.0 - cfl[kk]), 2) / sd + sky_to_m * fipow(cfl[kk], 2) / qcl[kk]) /
                    (cfl_to_m + sky_to_m);
          } else {
            g_mqc = 0.0;
          }
        } else if (i_pc2_homog_g_method == i_pc2_homog_g_width) {
          g_mqc = b_factor / (fmax2(qcl[kk] / cfl[kk], smallp) + fmax2(sd / (1.0 - cfl[kk]), smallp));
        } else {
          g_mqc = 0.0;  // not set in the Fortran for the rev method; unused there
        }

        dqcdt = al * (dqdt[kk] - alpha * dtdt[kk] - alpha_p * dpdt[kk]) + dldt[kk];

        tl = t[kk] - lcrcp * qcl[kk];
        if (l_mixing_ratio)
          qsat_wat_mix(&qsl_tl, &tl, &p_theta_levels[kk], 1);
        else
          qsat_wat(&qsl_tl, &tl, &p_theta_levels[kk], 1);

        qc = al * (q[kk] + qcl[kk] - qsl_tl);

        if (dbsdtbs0 != 0.0 || dbsdtbs1 != 0.0) {
          dbsdtbs = (dbsdtbs0 * timestep + dqcdt * dbsdtbs1) * std::exp(-dbsdtbs_exp * qc / (al * qsl_tl));
        } else {
          dbsdtbs = 0.0;
        }

        if (i_pc2_homog_g_method == i_pc2_homog_g_rev) {
          sde = qcl[kk] - qc;
          cfc = 1.0 - cfl[kk];

          s1 = (pdf_power + 2.0) * sde / cfc;
          s2 = (pdf_power + 2.0) * qcl[kk] / cfl[kk];

          if (s1 < smallp || s2 < smallp || std::fabs(dqcdt) < smallp) {
            deltacl_c[index_npt - 1] = 0.0;
            deltal = 0.0;
          } else {
            if (dqcdt >= s1) {
              deltacl_c[index_npt - 1] = 1.0 - cfl[kk];
              deltal = qc + dqcdt - qcl[kk];
            } else if (dqcdt <= -s2) {
              deltacl_c[index_npt - 1] = -cfl[kk];
              deltal = -qcl[kk];
            } else {
              cfc1 = cfc * frpow(1.0 - dqcdt / s1, pdf_power + 1.0);
              sde1 = sde * frpow(1.0 - dqcdt / s1, pdf_power + 2.0);
              cfl1 = 1.0 - cfc1;
              qcl1 = qc + dqcdt + sde1;

              cfl2 = cfl[kk] * frpow(1.0 + dqcdt / s2, pdf_power + 1.0);
              qcl2 = qcl[kk] * frpow(1.0 + dqcdt / s2, pdf_power + 2.0);
              cfc2 = 1.0 - cfl2;
              sde2 = qcl2 - (qc + dqcdt);

              if (std::fabs(cfl2 - cfl1) < smallp * fmin2(fmin2(fmin2(cfl1, cfl2), cfc1), cfc2)) {
                w2 = 0.5 - fsign(0.5, dqcdt);
                w1 = 1.0 - w2;
              } else {
                w1 = s1 - 0.5 * dqcdt;
                w2 = s2 + 0.5 * dqcdt;
                dqcfac = 0.5 * (s1 + s2) * dqcdt / (pdf_power + 2.0);
                cfl_diff = cfl2 - cfl1;
                qcl_diff = qcl2 - qcl1;

                a_coef = cfl_diff * (qcl_diff * (s1 + s2) - dqcfac * cfl_diff);
                b_coef = (sde1 * w2 + qcl1 * w1 - dqcfac * (cfl1 - cfc1)) * cfl_diff +
                         (cfl1 * w2 - cfc1 * w1) * qcl_diff;
                c_coef = sde1 * cfl1 * w2 - qcl1 * cfc1 * w1 + dqcfac * cfl1 * cfc1;

                w2 = -(2.0 * c_coef / b_coef) / (1.0 + std::sqrt(1.0 - 4.0 * a_coef * c_coef / fipow(b_coef, 2)));
                w2 = fmin2(fmax2(w2, 0.0), 1.0);

                if (dqcdt < 0.0) {
                  if (qcl1 < 0.0) w2 = fmax2(w2, fmin2(-qcl1 / qcl_diff + smallp, 1.0));
                  if (cfl1 < 0.0) w2 = fmax2(w2, fmin2(-cfl1 / cfl_diff + smallp, 1.0));
                } else {
                  if (sde2 < 0.0) w2 = fmin2(w2, fmax2(-sde1 / qcl_diff - smallp, 0.0));
                  if (cfc2 < 0.0) w2 = fmin2(w2, fmax2(cfc1 / cfl_diff - smallp, 0.0));
                }
                w1 = 1.0 - w2;

                qsl_new = qsl_tl + alpha * dtdt[kk] + alpha_p * dpdt[kk];
                alpha_lcrcp = alpha * lcrcp;
                p2al = (pdf_power + 2.0) / al;
                if (p2al * (w1 * sde1 + w2 * sde2) / (w1 * cfc1 + w2 * cfc2) >
                    qsl_new + alpha_lcrcp * (w1 * qcl1 + w2 * qcl2)) {
                  a_coef = alpha_lcrcp * qcl_diff * cfl_diff;
                  b_coef = cfl_diff * (qsl_new + alpha_lcrcp * qcl1) + qcl_diff * (p2al - cfc1 * alpha_lcrcp);
                  c_coef = sde1 * p2al - cfc1 * (qsl_new + alpha_lcrcp * qcl1);
                  w1 = -(2.0 * c_coef / b_coef) / (1.0 + std::sqrt(1.0 - 4.0 * a_coef * c_coef / fipow(b_coef, 2)));
                  if (dqcdt < 0.0) {
                    w2 = fmin2(fmax2(w1, w2), 1.0);
                  } else {
                    w2 = fmin2(fmax2(w1, 0.0), w2);
                  }
                  w1 = 1.0 - w2;
                }
              }

              deltacl_c[index_npt - 1] = w1 * cfl1 + w2 * cfl2 - cfl[kk];
              deltal = w1 * qcl1 + w2 * qcl2 - qcl[kk];
            }
          }
        } else {
          deltacl_c[index_npt - 1] = g_mqc * (dqcdt - (qc + dqcdt) * dbsdtbs);

          c_1 = cfl[kk] + deltacl_c[index_npt - 1];
          if (c_1 > 1.0) {
            deltacl_c[index_npt - 1] = 1.0 - cfl[kk];
            c_1 = 1.0;
          } else if (c_1 < 0.0) {
            c_1 = 0.0;
            deltacl_c[index_npt - 1] = (-cfl[kk]);
          }
          c_1 = 0.5 * (c_1 + cfl[kk]);
          deltal = c_1 * dqcdt + (qcl[kk] - qc * c_1) * dbsdtbs;

          if (l_fixbug_pc2_qcl_incr) {
            if (cfl[kk] + deltacl_c[index_npt - 1] == 0.0) deltal = -qcl[kk];
          }
        }

      } else if ((cfl[kk] >= (1.0 - cloud_rounding_tol) && cfl[kk] <= (1.0 + cloud_rounding_tol)) ||
                 (cfl[kk] >= (1.0 - cloud_rounding_tol) && l_fixbug_pc2_mixph)) {
        if (l_mixing_ratio)
          qsat_wat_mix(&qsl_t, &t[kk], &p_theta_levels[kk], 1);
        else
          qsat_wat(&qsl_t, &t[kk], &p_theta_levels[kk], 1);

        alpha = repsilon * lc * qsl_t / (r * fipow(t[kk], 2));
        al = 1.0 / (1.0 + lcrcp * alpha);
        alpha_p = -qsl_t / p_theta_levels[kk];
        deltal = al * (dqdt[kk] - alpha * dtdt[kk] - alpha_p * dpdt[kk]) + dldt[kk];

        deltacl_c[index_npt - 1] = 0.0;
      } else {
        deltal = 0.0;
      }

      if (l_pc2_homog_turb_q_neg && (q[kk] + dqdt[kk] - (deltal - dldt[kk]) < smallp)) {
        deltal = q[kk] + dqdt[kk] + dldt[kk] - smallp;
      }

      if (l_fixbug_pc2_qcl_incr) {
        if (qcl[kk] + deltal < 0.0) {
          deltal = -qcl[kk];
          qcl[kk] = 0.0;
        } else {
          qcl[kk] = qcl[kk] + deltal;
        }
      } else {
        qcl[kk] = qcl[kk] + deltal;
      }

      q[kk] = q[kk] + dqdt[kk] - (deltal - dldt[kk]);

      t[kk] = t[kk] + dtdt[kk] + lcrcp * (deltal - dldt[kk]);
    }

    if (npt > 0) {
      pc2_total_cf(npt, cfl_c, cff_c, deltacl_c, deltacf_c, cf_c);
    }

    {
      if (cfl[kk] > cloud_rounding_tol && cfl[kk] < (1.0 - cloud_rounding_tol)) {
        cf[kk] = cf_c[index_npt - 1];
        cfl[kk] = cfl[kk] + deltacl_c[index_npt - 1];
      }
    }
  }
}

}  // namespace lfric::physics
