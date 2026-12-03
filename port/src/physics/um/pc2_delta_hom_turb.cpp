// pc2_delta_hom_turb (UM large_scale_cloud/pc2_delta_hom_turb.f90).
#include "physics/um/pc2_delta_hom_turb.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/pc2_constants_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/timestep_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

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

  if (i_pc2_homog_g_method == i_pc2_homog_g_rev)
    throw std::runtime_error("pc2_delta_hom_turb: pc2_homog_g_method 'rev' not ported");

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

        dcflpc2(i, k) = g_mqc * (dqcdt - (qc + dqcdt) * dbsdtbs);
        c_1 = fmax2(0.0, fmin2((cfl(i, k) + dcflpc2(i, k)), 1.0));
        dcflpc2(i, k) = c_1 - cfl(i, k);
        c_1 = 0.5 * (c_1 + cfl(i, k));
        deltal = c_1 * dqcdt + (qcl(i, k) - qc * c_1) * dbsdtbs;
        if (l_fixbug_pc2_qcl_incr) {
          if (cfl(i, k) + dcflpc2(i, k) == 0.0) deltal = -qcl(i, k);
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
