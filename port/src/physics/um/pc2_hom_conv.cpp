// pc2_hom_conv (UM large_scale_cloud/pc2_hom_conv.f90), bit for bit for the
// hybrid sides-only erosion with the "cf" G method.
#include "physics/um/pc2_hom_conv.hpp"

#include <algorithm>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"
#include "physics/um/modules/pc2_constants_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/modules/water_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

void pc2_hom_conv(const double* p_theta_levels, double timestep, const double* t, const double* q,
                  const double* qcl, const double* cf, const double* cfl, const double* cff, const double* dtin,
                  const double* dqin, const double* dqclin, const double* dpdt, const double* dcflin, double* dtpc2,
                  double* dqpc2, double* dqclpc2, double* dcfpc2, double* dcflpc2, double pc2mixingrate,
                  double dbsdtbs1, int npnts) {
  using namespace pc2_constants_mod;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  using cloud_inputs_mod::i_pc2_erosion_method;
  using cloud_inputs_mod::i_pc2_erosion_numerics;
  using cloud_inputs_mod::i_pc2_homog_g_method;
  using cloud_inputs_mod::l_fixbug_pc2_mixph;
  using cloud_inputs_mod::l_fixbug_pc2_qcl_incr;

  constexpr double b_factor = (pdf_power + 1.0) / (pdf_power + 2.0);
  constexpr double smallp = 1.0e-10;
  (void)dbsdtbs1;  // used only with pc2eros_exp_rh (not ported)
  const bool l_mr_physics = gen_phys_inputs_mod::l_mr_physics;

  double alpha = 0, alpha_p = 0, al = 0, c_1 = 0, dbsdtbs = 0, dqcdt = 0, deltal = 0, cfl_to_m = 0, sky_to_m = 0;
  double g_mqc = 0, qc = 0, sd = 0, dcs = 0;
  double qsl_t = 0, qsl_tl = 0, tl = 0;
  double dqcl = 0, dcl = 0, midpoint_qcl = 0, tmp = 0, exposed_area = 0, satdiff = 0;

  if (!l_fixbug_pc2_qcl_incr || !l_fixbug_pc2_mixph)
    throw std::runtime_error("pc2_hom_conv: l_fixbug_pc2_* = false not ported");

  for (int i = 1; i <= npnts; ++i) {
    const int x = i - 1;  // element (i,1)

    if (cfl[x] > cloud_rounding_tol && cfl[x] < (1.0 - cloud_rounding_tol)) {
      if (l_mr_physics) qsat_wat_mix(&qsl_t, &t[x], &p_theta_levels[x], 1);
      else qsat_wat(&qsl_t, &t[x], &p_theta_levels[x], 1);

      alpha = repsilon * lc * qsl_t / (r * fipow(t[x], 2));
      al = 1.0 / (1.0 + lcrcp * alpha);
      alpha_p = -qsl_t / p_theta_levels[x];

      sd = al * (qsl_t - q[x]);

      if (i_pc2_homog_g_method == i_pc2_homog_g_cf) {
        if (qcl[x] > smallp && sd > smallp) {
          cfl_to_m = frpow(cfl[x], pdf_merge_power);
          sky_to_m = frpow(1.0 - cfl[x], pdf_merge_power);

          g_mqc = b_factor * (fipow(1.0 - cfl[x], 2) * cfl_to_m / (sd * (cfl_to_m + sky_to_m)) +
                              fipow(cfl[x], 2) * sky_to_m / (qcl[x] * (cfl_to_m + sky_to_m)));
        } else {
          g_mqc = 0.0;
        }
      } else if (i_pc2_homog_g_method == i_pc2_homog_g_width) {
        g_mqc = b_factor / (fmax2(qcl[x] / cfl[x], smallp) + fmax2(sd / (1.0 - cfl[x]), smallp));
      }

      dqcdt = al * (dqin[x] - alpha * dtin[x] - alpha_p * dpdt[x]) + dqclin[x];

      if (dcflin[x] > 0.0) {
        dcs = dcflin[x] / (1.0 - cfl[x]);
      } else if (dcflin[x] < 0.0) {
        dcs = dcflin[x] / (-cfl[x]);
      } else {
        dcs = 0.0;
      }
      dcs = fmax2(fmin2(dcs, 1.0), 0.0);

      dqcdt = dqcdt - al * dcs * (qsl_t - q[x]);

      tl = t[x] - lcrcp * qcl[x];
      if (l_mr_physics) qsat_wat_mix(&qsl_tl, &tl, &p_theta_levels[x], 1);
      else qsat_wat(&qsl_tl, &tl, &p_theta_levels[x], 1);

      qc = al * (q[x] + qcl[x] - qsl_tl);

      if (i_pc2_erosion_method == pc2eros_exp_rh) {
        throw std::runtime_error("pc2_hom_conv: pc2eros_exp_rh not ported");
      } else if (i_pc2_erosion_method == pc2eros_hybrid_sidesonly) {
        dbsdtbs = 0.0;
      } else {
        throw std::runtime_error("PC2_hom_conv: Attempting to use undefined i_pc2_erosion_method");
      }

      if (i_pc2_homog_g_method == i_pc2_homog_g_rev) {
        throw std::runtime_error("pc2_hom_conv: i_pc2_homog_g_rev not ported");
      } else {
        dcflpc2[x] = g_mqc * (dqcdt - (qc + dqcdt) * dbsdtbs);

        c_1 = fmax2(0.0, fmin2((cfl[x] + dcflpc2[x]), 1.0));

        dcflpc2[x] = c_1 - cfl[x];

        c_1 = 0.5 * (c_1 + cfl[x]);

        // l_fixbug_pc2_qcl_incr
        deltal = (c_1 * dqcdt) + ((qcl[x] - (qc * c_1)) * dbsdtbs);

        if (cfl[x] + dcflpc2[x] == 0.0) deltal = -qcl[x];
      }

      if (i_pc2_erosion_method == pc2eros_exp_rh) {
        throw std::runtime_error("pc2_hom_conv: pc2eros_exp_rh not ported");
      }

    } else if ((cfl[x] >= (1.0 - cloud_rounding_tol) && cfl[x] <= (1.0 + cloud_rounding_tol)) ||
               (cfl[x] >= (1.0 - cloud_rounding_tol) && l_fixbug_pc2_mixph)) {
      dcfpc2[x] = 0.0;
      dcflpc2[x] = 0.0;

      if (l_mr_physics) qsat_wat_mix(&qsl_t, &t[x], &p_theta_levels[x], 1);
      else qsat_wat(&qsl_t, &t[x], &p_theta_levels[x], 1);

      alpha = repsilon * lc * qsl_t / (r * fipow(t[x], 2));
      al = 1.0 / (1.0 + lcrcp * alpha);
      alpha_p = -qsl_t / p_theta_levels[x];
      deltal = al * (dqin[x] - alpha * dtin[x] - alpha_p * dpdt[x]) + dqclin[x];
    } else {
      dcfpc2[x] = 0.0;
      dcflpc2[x] = 0.0;

      deltal = 0.0;
    }

    // Hybrid PC2 erosion
    if (i_pc2_erosion_method == pc2eros_hybrid_sidesonly) {
      if (cfl[x] > cloud_rounding_tol && cfl[x] < (1.0 - cloud_rounding_tol)) {
        if (i_pc2_erosion_numerics == i_pc2_erosion_explicit) {
          satdiff = qsl_t - q[x];

          exposed_area = (2.0 * cfl[x]) - (2.0 * cfl[x] * cfl[x]);
          dqcl = -exposed_area * pc2mixingrate * satdiff * timestep;

          midpoint_qcl = qcl[x] + (0.5 * dqcl);
          tmp = (midpoint_qcl - (qc * cfl[x]));
          dcl = -g_mqc * qc * dqcl / tmp;

        } else if (i_pc2_erosion_numerics == i_pc2_erosion_implicit) {
          satdiff = qsl_t - q[x];
          exposed_area = (2.0 * cfl[x]) - (2.0 * cfl[x] * cfl[x]);
          dqcl = -exposed_area * pc2mixingrate * satdiff * timestep;

          dcl = -g_mqc * qc * dqcl / (qcl[x] - (qc * cfl[x]));

          if (dcl < 0.0 && dqcl < 0.0) {
            if (qcl[x] + deltal <= 0.0 || cfl[x] + dcflpc2[x] <= 0.0) {
              dqcl = 0.0;
              dcl = 0.0;
            } else {
              dqcl = dqcl * (qcl[x] + deltal) / (qcl[x] - dqcl);
              dcl = dcl * (cfl[x] + dcflpc2[x]) / (cfl[x] - dcl);
            }
          }
        } else if (i_pc2_erosion_numerics == i_pc2_erosion_analytic) {
          throw std::runtime_error("pc2_hom_conv: i_pc2_erosion_analytic not ported");
        }
      } else if ((cfl[x] >= (1.0 - cloud_rounding_tol) && cfl[x] <= (1.0 + cloud_rounding_tol)) ||
                 (cfl[x] >= (1.0 - cloud_rounding_tol) && l_fixbug_pc2_mixph)) {
        dqcl = 0.0;
        dcl = 0.0;
      } else {
        dcl = 0.0;
        dqcl = 0.0;
      }

      dcflpc2[x] = dcflpc2[x] + dcl;

      deltal = deltal + dqcl;

      if (qcl[x] + deltal <= 0.0) {
        dcflpc2[x] = -cfl[x];
        deltal = -qcl[x];
      }

      if (cfl[x] + dcflpc2[x] <= 0.0) {
        dcflpc2[x] = -cfl[x];
        deltal = -qcl[x];
      }

      if (cfl[x] + dcflpc2[x] > 1.0) dcflpc2[x] = 1.0 - cfl[x];

      // l_fixbug_pc2_mixph
      if (dcflpc2[x] > 0.0) {
        dcfpc2[x] = fmin2(dcflpc2[x], (1.0 - cf[x]));
      } else if (dcflpc2[x] < 0.0) {
        dcfpc2[x] = fmax2(dcflpc2[x], (cff[x] - cf[x]));
      } else {
        dcfpc2[x] = 0.0;
      }
    }

    dqclpc2[x] = deltal - dqclin[x];

    // l_fixbug_pc2_qcl_incr
    if (qcl[x] + dqclpc2[x] < 0.0) dqclpc2[x] = -qcl[x];

    dqpc2[x] = -dqclpc2[x];
    dtpc2[x] = lcrcp * dqclpc2[x];
  }
}

}  // namespace lfric::physics
