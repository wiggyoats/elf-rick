// pc2_delta_hom_turb (UM large_scale_cloud/pc2_delta_hom_turb.f90).
#include "science/physics_schemes/um/pc2_delta_hom_turb.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void pc2_delta_hom_turb(int n, int nlayers, V2<double> p_theta_levels, V2<double> t, V2<double> q, V2<double> qcl,
                        V2<double> cf, V2<double> cfl, V2<double> cff, V2<double> dtin, V2<double> dqin,
                        V2<double> dtpc2, V2<double> dqpc2, V2<double> dqclpc2, V2<double> dcfpc2,
                        V2<double> dcflpc2, double dbsdtbs0, double dbsdtbs1, bool l_mixing_ratio) {
  using namespace pc2_constants_mod;
  using cloud_inputs_mod::i_pc2_homog_g_method;
  using cloud_inputs_mod::l_fixbug_pc2_mixph;
  using cloud_inputs_mod::l_fixbug_pc2_qcl_incr;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  const double timestep = timestep_mod::timestep;

  constexpr double b_factor = (pdf_power + 1.0) / (pdf_power + 2.0);
  constexpr double smallp = 1.0e-10;


  double alpha = 0, al = 0, c_1 = 0, dbsdtbs = 0, dqcdt = 0, deltal = 0, cfl_to_m = 0, sky_to_m = 0, g_mqc = 0,
         qc = 0, sd = 0;
  double qsl_t = 0, qsl_tl = 0, tl = 0;

  for (int k = 1; k <= nlayers; ++k) {
    for (int i = 1; i <= n; ++i) {
      if (cfl(i, k) > cloud_rounding_tol && cfl(i, k) < (1.0 - cloud_rounding_tol)) {
        if (l_mixing_ratio) qsat_wat_mix(&qsl_t, &t(i, k), &p_theta_levels(i, k), 1);
        else qsat_wat(&qsl_t, &t(i, k), &p_theta_levels(i, k), 1);

        alpha = repsilon * lc * qsl_t / (r * fipow(t(i, k), 2));
        al = 1.0 / (1.0 + lcrcp * alpha);

        sd = al * (qsl_t - q(i, k));

        if (i_pc2_homog_g_method == i_pc2_homog_g_cf) {
          if (qcl(i, k) > smallp && sd > smallp) {
            cfl_to_m = frpow(cfl(i, k), pdf_merge_power);
            sky_to_m = frpow(1.0 - cfl(i, k), pdf_merge_power);
            g_mqc = b_factor * (fipow(1.0 - cfl(i, k), 2) * cfl_to_m / (sd * (cfl_to_m + sky_to_m)) +
                                fipow(cfl(i, k), 2) * sky_to_m / (qcl(i, k) * (cfl_to_m + sky_to_m)));
          } else {
            g_mqc = 0.0;
          }
        } else if (i_pc2_homog_g_method == i_pc2_homog_g_width) {
          g_mqc = b_factor / (fmax2(qcl(i, k) / cfl(i, k), smallp) + fmax2(sd / (1.0 - cfl(i, k)), smallp));
        }

        dqcdt = al * (dqin(i, k) - alpha * dtin(i, k));

        tl = t(i, k) - lcrcp * qcl(i, k);
        if (l_mixing_ratio) qsat_wat_mix(&qsl_tl, &tl, &p_theta_levels(i, k), 1);
        else qsat_wat(&qsl_tl, &tl, &p_theta_levels(i, k), 1);

        qc = al * (q(i, k) + qcl(i, k) - qsl_tl);

        if (dbsdtbs0 != 0.0 || dbsdtbs1 != 0.0) {
          dbsdtbs = (dbsdtbs0 * timestep + dqcdt * dbsdtbs1) * std::exp(-dbsdtbs_exp * qc / (al * qsl_tl));
        } else {
          dbsdtbs = 0.0;
        }

        if (i_pc2_homog_g_method == i_pc2_homog_g_rev) {
          const double sde = qcl(i, k) - qc;
          const double cfc = 1.0 - cfl(i, k);
          const double s1 = (pdf_power + 2.0) * sde / cfc;
          const double s2 = (pdf_power + 2.0) * qcl(i, k) / cfl(i, k);
          if (s1 < smallp || s2 < smallp || std::fabs(dqcdt) < smallp) {
            dcflpc2(i, k) = 0.0;
            deltal = 0.0;
          } else {
            if (dqcdt >= s1) {
              dcflpc2(i, k) = 1.0 - cfl(i, k);
              deltal = qc + dqcdt - qcl(i, k);
            } else if (dqcdt <= -s2) {
              dcflpc2(i, k) = -cfl(i, k);
              deltal = -qcl(i, k);
            } else {
              const double cfc1 = cfc * frpow(1.0 - dqcdt / s1, pdf_power + 1.0);
              const double sde1 = sde * frpow(1.0 - dqcdt / s1, pdf_power + 2.0);
              const double cfl1 = 1.0 - cfc1;
              const double qcl1 = qc + dqcdt + sde1;
              const double cfl2 = cfl(i, k) * frpow(1.0 + dqcdt / s2, pdf_power + 1.0);
              const double qcl2 = qcl(i, k) * frpow(1.0 + dqcdt / s2, pdf_power + 2.0);
              const double cfc2 = 1.0 - cfl2;
              const double sde2 = qcl2 - (qc + dqcdt);
              double w1, w2;
              const double mn = fmin2(fmin2(fmin2(cfl1, cfl2), cfc1), cfc2);
              if (std::fabs(cfl2 - cfl1) < smallp * mn) {
                w2 = 0.5 - fsign(0.5, dqcdt);
                w1 = 1.0 - w2;
              } else {
                w1 = s1 - 0.5 * dqcdt;
                w2 = s2 + 0.5 * dqcdt;
                const double dqcfac = 0.5 * (s1 + s2) * dqcdt / (pdf_power + 2.0);
                const double cfl_diff = cfl2 - cfl1;
                const double qcl_diff = qcl2 - qcl1;
                double a_coef = cfl_diff * (qcl_diff * (s1 + s2) - dqcfac * cfl_diff);
                double b_coef = (sde1 * w2 + qcl1 * w1 - dqcfac * (cfl1 - cfc1)) * cfl_diff +
                                (cfl1 * w2 - cfc1 * w1) * qcl_diff;
                double c_coef = sde1 * cfl1 * w2 - qcl1 * cfc1 * w1 + dqcfac * cfl1 * cfc1;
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
                const double qsl_new = qsl_tl + alpha * dtin(i, k);
                const double alpha_lcrcp = alpha * lcrcp;
                const double p2al = (pdf_power + 2.0) / al;
                if (p2al * (w1 * sde1 + w2 * sde2) / (w1 * cfc1 + w2 * cfc2) >
                    qsl_new + alpha_lcrcp * (w1 * qcl1 + w2 * qcl2)) {
                  a_coef = alpha_lcrcp * qcl_diff * cfl_diff;
                  b_coef = cfl_diff * (qsl_new + alpha_lcrcp * qcl1) + qcl_diff * (p2al - cfc1 * alpha_lcrcp);
                  c_coef = sde1 * p2al - cfc1 * (qsl_new + alpha_lcrcp * qcl1);
                  w1 = -(2.0 * c_coef / b_coef) / (1.0 + std::sqrt(1.0 - 4.0 * a_coef * c_coef / fipow(b_coef, 2)));
                  if (dqcdt < 0.0) w2 = fmin2(fmax2(w1, w2), 1.0);
                  else w2 = fmin2(fmax2(w1, 0.0), w2);
                  w1 = 1.0 - w2;
                }
              }
              dcflpc2(i, k) = w1 * cfl1 + w2 * cfl2 - cfl(i, k);
              deltal = w1 * qcl1 + w2 * qcl2 - qcl(i, k);
            }
          }
        } else {
        dcflpc2(i, k) = g_mqc * (dqcdt - (qc + dqcdt) * dbsdtbs);
        c_1 = fmax2(0.0, fmin2((cfl(i, k) + dcflpc2(i, k)), 1.0));
        dcflpc2(i, k) = c_1 - cfl(i, k);
        c_1 = 0.5 * (c_1 + cfl(i, k));
        deltal = c_1 * dqcdt + (qcl(i, k) - qc * c_1) * dbsdtbs;
        if (l_fixbug_pc2_qcl_incr) {
          if (cfl(i, k) + dcflpc2(i, k) == 0.0) deltal = -qcl(i, k);
        }
        }

        if (dcflpc2(i, k) > 0.0) {
          if (l_fixbug_pc2_mixph) dcfpc2(i, k) = fmin2(dcflpc2(i, k), (1.0 - cf(i, k)));
          else dcfpc2(i, k) = dcflpc2(i, k) * (1.0 - cf(i, k)) / (1.0 - cfl(i, k));
        } else if (dcflpc2(i, k) < 0.0) {
          if (l_fixbug_pc2_mixph) dcfpc2(i, k) = fmax2(dcflpc2(i, k), (cff(i, k) - cf(i, k)));
          else dcfpc2(i, k) = dcflpc2(i, k) * (cf(i, k) - cff(i, k)) / cfl(i, k);
        } else {
          dcfpc2(i, k) = 0.0;
        }
      } else if ((cfl(i, k) >= (1.0 - cloud_rounding_tol) && cfl(i, k) <= (1.0 + cloud_rounding_tol)) ||
                 (cfl(i, k) >= (1.0 - cloud_rounding_tol) && l_fixbug_pc2_mixph)) {
        dcfpc2(i, k) = 0.0;
        dcflpc2(i, k) = 0.0;
        if (l_mixing_ratio) qsat_wat_mix(&qsl_t, &t(i, k), &p_theta_levels(i, k), 1);
        else qsat_wat(&qsl_t, &t(i, k), &p_theta_levels(i, k), 1);
        alpha = repsilon * lc * qsl_t / (r * fipow(t(i, k), 2));
        al = 1.0 / (1.0 + lcrcp * alpha);
        deltal = al * (dqin(i, k) - alpha * dtin(i, k));
      } else {
        dcfpc2(i, k) = 0.0;
        dcflpc2(i, k) = 0.0;
        deltal = 0.0;
      }

      dqclpc2(i, k) = deltal;
      if (l_fixbug_pc2_qcl_incr) {
        if (qcl(i, k) + dqclpc2(i, k) < 0.0) dqclpc2(i, k) = -qcl(i, k);
      }
      dqpc2(i, k) = -dqclpc2(i, k);
      dtpc2(i, k) = lcrcp * dqclpc2(i, k);
    }
  }
}

}  // namespace lfric::physics
